# Usage: Rscript read_depth_sensitivity.R <one-arm checkout> <Reviewer 2 source_data directory>
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 2)
repo <- args[1]
source_dir <- args[2]
samples <- read.csv(file.path(source_dir, 'Environmental_samples.csv'))
runs <- read.csv(file.path(source_dir, 'SRA_run_reconciliation.csv'))
qc <- read.delim(file.path(repo, 'structural_analysis', 'outputs', 'q24_ordination_coordinates.tsv'))
stopifnot(nrow(samples) == 38L, nrow(qc) == 42L, nrow(runs) == 42L,
          !anyDuplicated(qc$sample_id), !anyDuplicated(runs$sample_id))
samples$input_reads <- qc$nRead[match(samples$sample_id, qc$sample_id)]
samples$sra_paired_spots <- runs$sra_paired_spots[match(samples$sample_id, runs$sample_id)]
stopifnot(all(is.finite(samples$input_reads)), all(is.finite(samples$sra_paired_spots)),
          identical(samples$input_reads < 1e6, samples$sra_paired_spots < 1e6), sum(samples$sra_paired_spots < 1e6) == 3)

ids <- samples$sample_id
long <- read.delim(file.path(repo, 'outputs', 'ecology_long.tsv'))
genes <- long[long$sample_id %in% ids & long$level == 'gene' & is.finite(long$value), ]
stopifnot(!anyDuplicated(genes[c('sample_id', 'feature')]))
arg <- unclass(xtabs(value ~ sample_id + feature, data = genes))[ids, , drop = FALSE]

profile <- function(file, keep) {
  input <- read.delim(file.path(repo, 'outputs', file), check.names = FALSE)
  input <- input[match(ids, input$sample_id), ]
  stopifnot(identical(input$sample_id, ids))
  matrix <- as.matrix(input[, keep(names(input)), drop = FALSE])
  matrix[is.na(matrix)] <- 0
  matrix
}
mge <- profile('MGE_copies_per_cell.tsv', function(x) x != 'sample_id')
tax <- profile('TAX_rel_abund.tsv', function(x) startsWith(x, 's__'))

relative <- function(x) sweep(x, 1, rowSums(x), '/')
bray <- function(x) as.dist(as.matrix(dist(x, 'manhattan')) / outer(rowSums(x), rowSums(x), '+'))
clr <- function(x, additive = FALSE) {
  if (additive) x <- x + 0.5 else x[x == 0] <- 0.5
  x <- log(x)
  sweep(x, 1, rowMeans(x), '-')
}
methods <- list(Bray_Curtis = bray,
                Bray_Curtis_sample_shares = function(x) bray(relative(x)),
                Jaccard = function(x) dist(x > 0, 'binary'),
                Hellinger = function(x) dist(sqrt(relative(x))),
                Aitchison_zero_replacement = function(x) dist(clr(x)),
                Aitchison_additive = function(x) dist(clr(x, TRUE)))
cut_profile <- function(x, take) {
  x <- x[take, , drop = FALSE]
  x[, colSums(x) > 0, drop = FALSE]
}
spearman <- function(a, b) cor(as.numeric(a), as.numeric(b), method = 'spearman')
distance_r2 <- function(d, groups) {
  q <- as.matrix(d)^2
  total <- sum(q) / (2 * length(groups))
  within <- sum(vapply(split(seq_along(groups), groups), function(i) sum(q[i, i]) / (2 * length(i)), 0.0))
  1 - within / total
}
group_ari <- function(labels, comparison) {
  table <- table(labels, comparison)
  a <- sum(choose(rowSums(table), 2)); b <- sum(choose(colSums(table), 2))
  expected <- a * b / choose(length(labels), 2)
  (sum(choose(table, 2)) - expected) / ((a+b)/2 - expected)
}

compare <- function(subset, take) {
  profiles <- lapply(list(arg, mge, tax), cut_profile, take = take)
  do.call(rbind, lapply(names(methods), function(key) {
    d <- lapply(profiles, methods[[key]])
    data.frame(subset, samples = sum(take), method = key,
               spearman_ARG_MGE = spearman(d[[1]], d[[2]]),
               spearman_ARG_taxonomy = spearman(d[[1]], d[[3]]))
  }))
}
above_threshold <- samples$sra_paired_spots >= 1e6
direct <- is.na(samples$prefilter_um)
fits <- rbind(compare('all', rep(TRUE, nrow(samples))),
              compare('depth screen', above_threshold),
              compare('depth screen, direct filtration', above_threshold & direct),
              compare('depth screen, prefiltered', above_threshold & !direct))

clean_distance <- bray(cut_profile(arg, above_threshold))
remaining <- samples[above_threshold, ]
fit <- cluster::pam(clean_distance, 2, diss = TRUE)
coordinates <- cmdscale(clean_distance, 2, eig = TRUE)
summary <- data.frame(n = nrow(remaining), four_water_types_R2 = distance_r2(clean_distance, remaining$site_type),
                      fitted_cluster_R2 = distance_r2(clean_distance, fit$clustering),
                      ARI_against_prior_assignments = group_ari(fit$clustering, remaining$cluster),
                      mean_silhouette = fit$silinfo$avg.width,
                      axes_1 = coordinates$eig[1] / sum(coordinates$eig[coordinates$eig > 0]),
                      axes_2 = coordinates$eig[2] / sum(coordinates$eig[coordinates$eig > 0]))
stopifnot(sum(above_threshold) == 35)
write.csv(samples, 'read_depth_author_audit.csv', row.names = FALSE)
write.csv(fits, 'read_depth_sensitivity.csv', row.names = FALSE)
write.csv(summary, 'read_depth_ordination_summary.csv', row.names = FALSE)
print(samples[!above_threshold, c('sample_id','site_type','sra_paired_spots','input_reads')], row.names = FALSE)
print(fits[fits$subset %in% c('all','depth screen') | fits$method == 'Bray_Curtis', ], row.names = FALSE)
print(summary, row.names = FALSE)
