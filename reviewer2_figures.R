# Usage: Rscript reviewer2_figures.R <one-arm checkout> <revision directory>
arguments <- commandArgs(trailingOnly = TRUE)
stopifnot(length(arguments) == 2)
repo <- arguments[1]; revision <- arguments[2]
source_dir <- file.path(revision, 'source_data')
fig_dir <- file.path(revision, 'figures_main')
supp_dir <- file.path(revision, 'supplementary_extended', 'supplementary_information')
components <- file.path(revision, 'figure_components')
for (path in c(fig_dir, supp_dir, components, file.path(revision, 'supplementary_extended', 'figures_extended_data'))) {
  dir.create(path, showWarnings = FALSE, recursive = TRUE)
}
archive <- file.path(repo, 'final-template', 'submission', 'final_package', 'source_data')
read_panel <- function(name) read.csv(file.path(archive, paste0(name, '_source.csv')))
export <- function(data, name) write.csv(data, file.path(source_dir, paste0(name, '.csv')), row.names = FALSE)
output <- function(where, name, width, height) {
  grDevices::pdf(file.path(where, paste0(name, '.pdf')), width, height, useDingbats = FALSE, family = 'Helvetica')
  par(mgp = c(2.05, 0.62, 0), tcl = -0.25, las = 1, bty = 'l', cex.axis = 0.83, cex.lab = 0.88)
}
close_plot <- function() invisible(grDevices::dev.off())
types <- c('Hospital wastewater', 'Centralised wastewater', 'Freshwater', 'Marine')
type_col <- setNames(c('#794BA1', '#428257', '#476B95', '#C66427'), types)
group_col <- c(Main = '#3B6589', `Low-burden` = '#B7533C')
group_pch <- c(Main = 16, `Low-burden` = 17)
panel <- function(id) mtext(id, side = 3, adj = -0.035, line = 0.20, font = 2, cex = 1.05)

totals <- read.csv(file.path(source_dir, 'Fig1_panela_source.csv'), check.names = FALSE)
ids <- totals$sample_id
stopifnot(length(ids) == 38, !anyDuplicated(ids))
arg_total <- totals[[2]]; mge_total <- totals[[3]]
group <- factor(totals$cluster_label, levels = names(group_col))
meta <- read.delim(file.path(repo, 'metadata_samples.tsv'))
meta <- meta[match(ids, meta$sample_id), ]
stopifnot(identical(meta$sample_id, ids), all(meta$is_control == 0), all(meta$is_optimization == 0))
site_type <- factor(meta$site_type, levels = types)
stopifnot(identical(as.integer(table(site_type)), c(14L, 8L, 8L, 8L)))
campaign <- ifelse(meta$year == 'Y1', 'Y1', 'P4')
symbols <- ifelse(campaign == 'Y1', 16, 17)
is_wastewater <- meta$domain == 'WW'
stopifnot(all(meta$treatment[is_wastewater] %in% c('treated','untreated')))
prefiltered <- is_wastewater & meta$treatment %in% 'untreated'
stopifnot(sum(prefiltered) == 13, sum(!prefiltered) == 25)
sample_meta <- data.frame(sample_id = ids, campaign, site_type, cluster = group,
                          wastewater_treatment = meta$treatment,
                          prefilter_um = ifelse(prefiltered, 0.45, NA_real_),
                          collection_membrane_um = 0.22)
export(sample_meta, 'Environmental_samples')

long <- read.delim(file.path(repo, 'outputs', 'ecology_long.tsv'))
from_long <- function(input, level) {
  data <- input[input$sample_id %in% ids & input$level == level & is.finite(input$value), ]
  stopifnot(!anyDuplicated(data[c('sample_id', 'feature')]))
  abundance <- xtabs(value ~ sample_id + feature, data = data)
  result <- unclass(abundance)[ids, , drop = FALSE]
  result[, colSums(result) > 0, drop = FALSE]
}
genes <- from_long(long, 'gene')
classes <- from_long(long, 'type')
stopifnot(max(abs(rowSums(genes) - arg_total)) < 1e-10, ncol(classes) == 30L)
read_wide <- function(name, keep) {
  wide <- read.delim(file.path(repo, 'outputs', name), check.names = FALSE)
  wide <- wide[match(ids, wide$sample_id), , drop = FALSE]
  stopifnot(identical(wide$sample_id, ids))
  matrix <- as.matrix(wide[, keep(names(wide)), drop = FALSE])
  matrix[is.na(matrix)] <- 0
  matrix[, colSums(matrix) > 0, drop = FALSE]
}
mge <- read_wide('MGE_copies_per_cell.tsv', function(names) names != 'sample_id')
tax <- read_wide('TAX_rel_abund.tsv', function(names) startsWith(names, 's__'))
stopifnot(max(abs(rowSums(mge)-mge_total)) < 1e-10)
relative <- function(data) sweep(data, 1, rowSums(data), '/')
bray <- function(data) {
  b <- as.matrix(dist(data, method = 'manhattan')) / outer(rowSums(data), rowSums(data), '+')
  diag(b) <- 0
  as.dist(b)
}
jaccard <- function(data) dist(data > 0, method = 'binary')
clr <- function(data, add_all = FALSE) {
  if (add_all) data <- data + 0.5 else data[data == 0] <- 0.5
  logged <- log(data)
  sweep(logged, 1, rowMeans(logged), '-')
}
ordination <- function(distance, k = 5) {
  axes <- cmdscale(distance, k, eig = TRUE)
  list(scores = axes$points, percent = 100 * axes$eig[seq_len(k)] / sum(axes$eig[axes$eig > 0]))
}
distance_r2 <- function(distance, labels) {
  squares <- as.matrix(distance)^2
  total <- sum(squares) / (2 * length(labels))
  within <- sum(vapply(split(seq_along(labels), labels), function(i) sum(squares[i, i]) / (2 * length(i)), 0.0))
  1 - within / total
}
arg_dist <- bray(genes); mge_dist <- bray(mge); tax_dist <- bray(tax)
arg_ord <- ordination(arg_dist); mge_ord <- ordination(mge_dist); tax_ord <- ordination(tax_dist)
stopifnot(max(abs(arg_ord$percent[1:2] - c(37.678, 15.003))) < 0.002)
pam <- cluster::pam(arg_dist, 2, diss = TRUE)$clustering
stopifnot(all(table(pam, group) %in% c(0,14,24)))
group_r2 <- distance_r2(arg_dist, group)
site_r2 <- distance_r2(arg_dist, site_type)
counts <- as.data.frame(table(site_type, group)); export(counts, 'Site_type_cluster_counts')
export(as.data.frame(table(campaign, group)), 'Campaign_cluster_counts')
export(data.frame(comparison = c('Group, gene level', 'Group, class level', 'Four water types, gene level', 'Wastewater vs surface water, gene level'),
                  r_squared = c(group_r2, distance_r2(bray(classes), group), site_r2, distance_r2(arg_dist, meta$domain == 'WW'))), 'Environmental_distance_summaries')
within_filtration <- function(take, label) {
  arg <- bray(genes[take, , drop = FALSE])
  mobility <- bray(mge[take, , drop = FALSE])
  taxonomy <- bray(tax[take, , drop = FALSE])
  water <- droplevels(site_type[take])
  data.frame(filtration = label, n = sum(take), water_types = nlevels(water),
             Spearman_ARG_MGE = cor(as.numeric(arg), as.numeric(mobility), method = 'spearman'),
             Spearman_ARG_Taxonomy = cor(as.numeric(arg), as.numeric(taxonomy), method = 'spearman'),
             Water_type_R2 = distance_r2(arg, water),
             Wastewater_surface_R2 = if (all(is_wastewater[take])) NA_real_ else distance_r2(arg, is_wastewater[take]))
}
filtration <- rbind(within_filtration(!prefiltered, 'Direct to 0.22 um'),
                    within_filtration(prefiltered, '0.45 um prefilter, then 0.22 um'))
export(filtration, 'Filtration_stratified_distances')
print(filtration, row.names = FALSE)
message(sprintf('Retained features: ARG genes %d; classes %d; MGE %d; taxonomy %d', ncol(genes), ncol(classes), ncol(mge), ncol(tax)))

ordination_points <- function(ord, title = '') {
  plot(ord$scores[,1:2], pch = symbols, col = type_col[site_type], cex = 1.08,
       xlab = sprintf('PCoA 1 (%.1f%%)', ord$percent[1]), ylab = sprintf('PCoA 2 (%.1f%%)', ord$percent[2]), main = title, cex.main = 1)
}
environment_legend <- function() {
  legend('center', legend = c(types, 'Y1 campaign', 'P4 campaign'), ncol = 3,
         col = c(type_col, 'grey25','grey25'), pch = c(rep(16,4),16,17), bty = 'n', cex = 0.89, pt.cex = 1.1)
}

# Figure 1 aligns the site labels and marker-normalised sums to the same 38 IDs.
ppm_long <- read.delim(file.path(repo, 'outputs', 'surveillance_long.tsv'))
ppm <- rowSums(from_long(ppm_long, 'gene'))
totals$site_name <- NULL
totals$legacy_PCoA1 <- NULL
totals$PCoA1 <- NULL
totals$site_type <- as.character(site_type)
totals$PCoA1 <- arg_ord$scores[,1]
export(totals, 'Fig1_panela_source')
export(data.frame(sample_meta, ARG_hits_per_million_input_reads = ppm,
                  total_ARG_copies_per_estimated_genome_equivalent = arg_total), 'Fig1_panelb_source')
export(data.frame(sample_meta, PCoA1 = arg_ord$scores[,1], PCoA2 = arg_ord$scores[,2]), 'Fig1_panelc_source')
output(fig_dir, 'Fig1-reviewer2', 8.5, 7.65)
layout(rbind(c(1,2), c(1,3), c(4,4), c(5,5)), heights = c(1.1,1.1,2,0.4))
par(mar = c(4.3,4.5,1.35,0.7))
plot(mge_total, arg_total, pch = symbols, col = type_col[site_type], cex = 1.05,
     xlab = 'MGE marker copies per estimated genome equivalent', ylab = 'ARG copies per estimated genome equivalent')
abline(v = median(mge_total), h = median(arg_total), col = 'grey72', lty = 2)
legend('topleft', legend = sprintf('Spearman rho = %.2f', cor(mge_total,arg_total,method='spearman')), bty = 'n', cex = 0.82)
panel('a')
for (which in seq_along(c(ppm[1], arg_total[1]))) {
  measurement <- list(ppm, arg_total)[[which]]
  label <- c('ARG hits per million reads', 'ARG copies per estimated genome equivalent')[which]
  par(mar = c(2.65,6.2,1.3,0.7))
  boxplot(measurement ~ site_type, horizontal = TRUE, axes = FALSE, outline = FALSE, col = 'white',
          ylab = '', xlab = '', boxwex = 0.6)
  axis(1); axis(2, at = 1:4, labels = c('Hospital WW','Centralised WW','Freshwater','Marine'), tick = FALSE, line = -0.2, cex.axis = .74)
  points(measurement, as.integer(site_type), col = adjustcolor(type_col[site_type], 0.76), pch = symbols, cex = 0.72)
  mtext(label, side = 1, line = 1.6, cex = .69)
  if (which == 1) panel('b')
}
par(mar = c(3.3,4.5,1.15,1.4))
ordination_points(arg_ord); panel('c')
par(mar = c(0,0,0,0)); plot.new(); environment_legend(); close_plot()

# Figure 2 components. A single test family contains all 30 represented classes.
aligned <- read_panel('Fig2_panela')
export(aligned[,c('sample_id','Dim1','Dim2','resolution','cluster_label')], 'Fig2_panela_source')
ref <- aligned[aligned$resolution == 'Class', ]
output(components, 'Fig2a', 8.1, 2.65)
layout(rbind(c(1,2),c(3,3)),heights=c(1,.16))
par(mar = c(3.5,3.6,1.45,0.65))
for (rank in c('Subtype','Gene')) {
  target <- aligned[tolower(aligned$resolution) == tolower(rank), ]
  stopifnot(nrow(target) == 38)
  target <- target[match(ref$sample_id, target$sample_id), ]
  z <- range(c(ref$Dim1, target$Dim1)); y <- range(c(ref$Dim2, target$Dim2))
  plot(ref$Dim1, ref$Dim2, col = group_col[ref$cluster_label], pch = 1, xlim = z, ylim = y,
       xlab = 'Aligned dimension 1', ylab = 'Aligned dimension 2', main = paste('Drug class to', tolower(rank)), cex.main = .9)
  segments(ref$Dim1, ref$Dim2, target$Dim1, target$Dim2, col = adjustcolor(group_col[ref$cluster_label], .52))
  points(target$Dim1, target$Dim2, col = group_col[ref$cluster_label], pch = 16, cex = 0.8)
  if (rank == 'Subtype') panel('a')
}
par(mar=rep(0,4)); plot.new()
legend('center',c('Drug class','Aligned target','Main','Low-burden'),pch=c(1,16,16,16),col=c('grey25','grey25',group_col),
       horiz=TRUE,bty='n',cex=.76)
close_plot()

rank_test <- function(data) wilcox.test(data[group == 'Main'], data[group == 'Low-burden'], exact = FALSE)$p.value
class_summary <- data.frame(drug_class = colnames(classes), P = apply(classes, 2, rank_test))
class_summary$q_BH <- p.adjust(class_summary$P, 'BH')
iqr <- function(data) apply(data, 2, quantile, c(.25,.5,.75), names = FALSE)
main <- iqr(classes[group == 'Main',]); low <- iqr(classes[group == 'Low-burden',])
class_summary <- cbind(class_summary, setNames(as.data.frame(t(main)), c('Main_q25','Main_median','Main_q75')),
                      setNames(as.data.frame(t(low)), c('Low_q25','Low_median','Low_q75')))
class_summary <- class_summary[order(class_summary$Main_median), ]
export(class_summary, 'Fig2_panelb_source')
export(data.frame(sample_meta, classes, check.names = FALSE), 'ARG_class_abundances')
message(sprintf('Fig2b BH <.05: %d, higher Main: %d; polymyxin q=%.8f', sum(class_summary$q_BH < .05),
                sum(class_summary$q_BH < .05 & class_summary$Main_median > class_summary$Low_median), class_summary$q_BH[class_summary$drug_class == 'polymyxin']))
output(components, 'Fig2b', 5.15, 6.08)
par(mar = c(3.6,9.65,1.55,0.5), cex.axis = 0.73)
log_display <- function(a) log10(1 + 1e5*a)
y <- seq_len(nrow(class_summary))
ticks <- c(0, 1e-5,1e-4,1e-3,1e-2,.1,1,10)
plot(NA, xlim = range(log_display(ticks)), ylim = c(0.4, length(y)+3), axes = FALSE, xlab = '', ylab = '')
abline(v = log_display(ticks), col = 'grey92')
axis(1, at = log_display(ticks), labels = c('0','1e-5','1e-4','1e-3','0.01','0.1','1','10'), cex.axis = .75)
class_labels <- sub('macrolide-lincosamide-streptogramin', 'MLS', gsub('_', ' ', class_summary$drug_class), fixed=TRUE)
axis(2, at = y, labels = class_labels, las = 1, tick = FALSE, cex.axis = 0.74)
mtext('ARG copies per estimated genome equivalent', side = 1, line = 2, cex = .72)
for (g in names(group_col)) {
  prefix <- if (g == 'Main') 'Main' else 'Low'
  yy <- y + if (g == 'Main') .16 else -.16
  segments(log_display(class_summary[[paste0(prefix,'_q25')]]), yy,
           log_display(class_summary[[paste0(prefix,'_q75')]]), yy, col = group_col[g], lwd = 1.3)
  points(log_display(class_summary[[paste0(prefix,'_median')]]), yy, col = group_col[g], pch = group_pch[g], cex = 0.67)
}
legend('topright', names(group_col), pch = group_pch, col = group_col, bty = 'n', horiz = TRUE, cex = .74)
panel('b'); close_plot()

# Figure 3a and 3b are rendered from the exact archived plotting data.
fig3a <- read_panel('Fig3_panela'); fig3b <- read_panel('Fig3_panelb')
export(fig3a, 'Fig3_panela_source'); export(fig3b, 'Fig3_panelb_source')
output(components, 'Fig3a', 5.1, 3.2)
layout(rbind(1,2,3), heights = c(1,1,.29))
rank_x <- c(Phylum = 1, Class = 2, Order = 3, Family = 4, Genus = 5, Species = 6,
            Type = 2, Subtype = 4, Gene = 6)
dom_col <- c(ARG = '#3B6589', Taxonomy = '#B7533C')
for (metric in unique(fig3a$metric)) {
  vals <- fig3a[fig3a$metric == metric, ]
  par(mar = c(1.55,4.6,1.15,0.55))
  plot(NA, axes = FALSE, xlab = '', ylab = metric, ylim = extendrange(vals$value, f = .12), xlim = c(.88,6.12), cex.lab = .77)
  axis(2, cex.axis = .76)
  axis(1, at = 1:6, labels = FALSE)
  mtext(c('Phylum','Class','Order','Family','Genus','Species'), at = 1:6, side = 1, line = .45, cex = .55)
  for (domain in unique(vals$domain)) {
    d <- vals[vals$domain == domain, ]; d <- d[order(d$level_order), ]
    lines(rank_x[d$level], d$value, type = 'o', pch = if (domain=='ARG') 16 else 17, col = dom_col[domain])
  }
  if (metric == unique(fig3a$metric)[1]) panel('a')
}
par(mar = rep(0,4)); plot.new()
legend('center', c('ARG: class, subtype, gene', 'Taxonomy: phylum to species'),
       pch = c(16,17), col = dom_col, horiz = TRUE, bty = 'n', cex = .73)
close_plot()
output(components, 'Fig3b', 5.1, 3.2)
layout(rbind(1,2), heights = c(1,.24)); par(mar = c(3,3.5,1.15,.45))
pairs <- unique(fig3b$pair); pair_cols <- c('#37698E','#BA6025')
plot(fig3b$coarse, fig3b$fine, xlab = 'Coarser PCoA axis 1', ylab = 'Finer PCoA axis 1',
     pch = group_pch[fig3b$group], col = adjustcolor(pair_cols[match(fig3b$pair,pairs)], .8), cex = .85)
abline(a = 0, b = 1, col = 'grey75', lty = 3); panel('b')
par(mar = rep(0,4)); plot.new()
legend('center', c('Class to subtype','Subtype to gene','Main','Low-burden'), col = c(pair_cols, 'grey25','grey25'),
       pch = c(16,16,16,17), ncol = 2, bty = 'n', cex = .72)
close_plot()

fig3c <- read_panel('Fig3_panelc')
by_level <- lapply(list(Class = classes, Subtype = from_long(long,'subtype'), Gene = genes), bray)
comparisons <- do.call(rbind,lapply(combn(names(by_level),2,simplify=FALSE),function(keys) {
  a <- by_level[[keys[1]]]; b <- by_level[[keys[2]]]
  x <- cmdscale(a,2); y <- cmdscale(b,2)
  pr2 <- sum(svd(crossprod(x,y),nu=0,nv=0)$d)^2 / (sum(x*x)*sum(y*y))
  data.frame(comparison=paste(keys,collapse=' / '), metric=c('Distance correlation','Procrustes R squared'),
             value=c(cor(as.numeric(a),as.numeric(b),method='spearman'),pr2))
}))
fig3d <- rbind(comparisons,data.frame(comparison=paste(names(by_level),'/ water type'),
             metric='Water-type R squared',value=vapply(by_level,distance_r2,0.0,labels=site_type)))
fig3e <- read_panel('Fig3_panele'); fig3f <- read_panel('Fig3_panelf')
for (suffix in letters[3:6]) export(get(paste0('fig3',suffix)), paste0('Fig3_panel',suffix,'_source'))
output(components,'Fig3c-f',9.6,5.8)
layout(rbind(c(1,2),c(1,3),c(1,4),c(5,5)),heights=c(1.35,1,1,.42))
par(mar=c(3.2,9.6,1.05,.55))
fig3c <- fig3c[order(fig3c$delta_sil),]
barplot(fig3c$delta_sil, horiz=TRUE, names.arg=gsub('_',' ',fig3c$type_short),las=1,
        cex.names=.70,border=NA,col=ifelse(fig3c$delta_sil<0,'#B7533C','#498083'),xlab='Change in silhouette width')
panel('c')
dcols <- c('Distance correlation'='#3B6589','Procrustes R squared'='#498083','Water-type R squared'='#B7533C')
par(mar=c(2.9,7.2,1.05,.55))
dlabels <- unique(fig3d$comparison)
row <- rev(seq_along(dlabels))
plot(NA,xlim=c(0,1.02),ylim=range(row)+c(-.28,.28),yaxt='n',xlab='Association summary',ylab='')
axis(2,at=row,labels=dlabels,tick=FALSE,cex.axis=.68)
points(fig3d$value,row[match(fig3d$comparison,dlabels)],col=dcols[fig3d$metric],pch=c(16,17,15)[match(fig3d$metric,names(dcols))],cex=.82)
panel('d')
curves <- function(data,x,label,id) {
  par(mar=c(2.8,4.0,1.05,.55))
  plot(NA,ylim=extendrange(data$value,f=.14),xlim=range(data[[x]]),xlab=label,ylab='Statistic')
  for (i in seq_along(unique(data$metric))) {
    d <- data[data$metric==unique(data$metric)[i],]
    lines(d[[x]],d$value,type='o',pch=c(16,17)[i],col=c('#527C9F','#BF5B29')[i],cex=.65)
  }
  panel(id)
}
curves(fig3e,'pct_removed','Rarest genes removed (%)','e')
curves(fig3f,'n_removed','Most abundant genes removed (count)','f')
par(mar=rep(0,4)); plot.new()
legend('center',c(names(dcols),'Silhouette','Cluster R squared'),col=c(dcols,'#527C9F','#BF5B29'),
       pch=c(16,17,15,16,17),bty='n',horiz=TRUE,cex=.72)
close_plot()

# Figure 4a reuses the main figure's gene-level coordinates.
export(data.frame(sample_meta, PCoA1 = arg_ord$scores[,1], PCoA2 = arg_ord$scores[,2], MGE_marker_copies_per_estimated_genome_equivalent = mge_total), 'Fig4_panela_source')
output(components, 'Fig4a', 4, 2.52)
layout(rbind(1,2), heights=c(1,.39))
par(mar = c(2.9,3.65,1.25,0.4))
pal <- hcl.colors(6, 'Viridis'); edges <- 0:6*4
stopifnot(max(mge_total) <= max(edges))
plot(arg_ord$scores[,1:2], pch = 16, col = pal[cut(mge_total, edges, include.lowest = TRUE)],
     xlab = 'ARG PCoA 1', ylab = 'ARG PCoA 2')
panel('a')
par(mar=rep(0,4)); plot.new()
text(.5,.8,'MGE marker copies per estimated genome equivalent',cex=.65)
legend('bottom', legend = paste0(head(edges,-1),'-',tail(edges,-1)),
       pch = 16, col = pal, horiz = TRUE, bty = 'n', cex = .60)
close_plot()
for (suffix in letters[2:6]) export(read_panel(paste0('Fig4_panel',suffix)), paste0('Fig4_panel',suffix,'_source'))
class_pred <- read_panel('Fig4_panelb')
output(components, 'Fig4b', 4, 2.52)
par(mar = c(3.3,3.65,1.25,0.4))
plot(class_pred$actual,class_pred$predicted, pch = group_pch[class_pred$cluster_label], col = group_col[class_pred$cluster_label],
     xlab = 'Observed class-level ARG PCoA 1', ylab = 'Predicted ARG PCoA 1')
abline(0,1,lty=3,col='grey50'); panel('b')
legend('topleft', legend = sprintf('Squared correlation = %.3f', cor(class_pred$actual,class_pred$predicted)^2), bty = 'n', cex = .7)
close_plot()

# Fig. 6 retains the archived variance partition and the fixed-axis site holdout.
vpart <- read_panel('Fig6_panela'); pred <- read_panel('Fig6_panelb')
pred$site_type <- as.character(site_type[match(pred$sample_id, ids)])
pred$site_name <- NULL; pred$water_type <- NULL; pred$domain <- NULL; pred$subdomain <- NULL
export(vpart, 'Fig6_panela_source'); export(pred, 'Fig6_panelb_source')
output(fig_dir, 'Fig6-reviewer2', 8.1, 3.8)
par(mfrow = c(1,2), mar = c(3.55,4.1,2.1,.68))
bar_positions <- barplot(100*vpart$R2, names.arg = c('Unique\nMGE','Shared','Unique\ntaxonomy','Residual'),
        col = c('#C66427','#C0A47B','#794BA1','#CED3D6'), border = NA, ylim = c(0,49),
        ylab = 'Adjusted variance fraction (%)', main = 'Variance partition', cex.names = 0.83, cex.main = .91)
text(bar_positions, 100*vpart$R2 + 2, sprintf('%.1f%%',100*vpart$R2), cex = .8)
panel('a')
plot(pred$actual,pred$predicted, asp = 1, pch = 16, col = type_col[pred$site_type],
     xlab = 'Observed gene-level ARG PCoA 1', ylab = 'Predicted ARG PCoA 1', main = 'Site holdouts on fixed axes', cex.main = .91)
abline(0,1,lty=3,col='grey50'); panel('b')
legend('topleft', legend = sprintf('Squared correlation = %.3f', cor(pred$actual,pred$predicted)^2), bty = 'n', cex = .74)
legend('bottomright', types, col = type_col, pch = 16, bty = 'n', cex = .63)
close_plot()

# Group-matching and full-distance coupling across feature transformations.
dis <- list('Bray-Curtis: marker abundance' = bray, 'Bray-Curtis: sample shares' = function(x) bray(relative(x)),
            Jaccard = jaccard, Hellinger = function(x) dist(sqrt(relative(x))),
            'Aitchison: replace zeros' = function(x) dist(clr(x)),
            'Aitchison: add 0.5' = function(x) dist(clr(x, TRUE)))
ari <- function(a,b) {
  counts <- table(a,b)
  within <- sum(choose(counts,2)); a_pairs <- sum(choose(rowSums(counts),2)); b_pairs <- sum(choose(colSums(counts),2))
  chance <- a_pairs*b_pairs/choose(length(a),2)
  (within-chance)/((a_pairs+b_pairs)/2-chance)
}
metrics <- do.call(rbind, lapply(names(dis), function(method) {
  d <- dis[[method]]; a <- d(genes); m <- d(mge); t <- d(tax)
  fit <- cluster::pam(a, 2, diss = TRUE)
  data.frame(method, ARI_vs_Bray_Curtis = ari(pam,fit$clustering), mean_silhouette = fit$silinfo$avg.width,
             smaller_group = min(table(fit$clustering)), larger_group = max(table(fit$clustering)),
             Spearman_ARG_MGE = cor(as.numeric(a),as.numeric(m),method='spearman'),
             Spearman_ARG_Taxonomy = cor(as.numeric(a),as.numeric(t),method='spearman'))
}))
export(metrics, 'Supp_FigS4_source')
print(metrics, row.names = FALSE)
output(supp_dir, 'Supp_FigS4-reviewer2', 8.2, 4.8)
layout(rbind(c(1,2),c(3,3)), heights = c(1,.19))
y <- rev(seq_len(nrow(metrics)))
par(mar = c(3.8,11,1.6,.5))
plot(NA,xlim=c(-.05,1.06),ylim=range(y)+c(-.45,.45),yaxt='n',xlab='Partition agreement and separation',ylab=''); axis(2,at=y,labels=metrics$method,tick=FALSE,cex.axis=.73)
abline(v = 0, lty = 3, col = 'grey65')
points(metrics$ARI_vs_Bray_Curtis, y+.10, pch=16,col='#3B6589'); points(metrics$mean_silhouette,y-.10,pch=17,col='#B7533C'); panel('a')
par(mar = c(3.8,.62,1.6,.8))
plot(NA,xlim=c(0,1),ylim=range(y)+c(-.45,.45),yaxt='n',xlab='Spearman correlation of distances',ylab='')
points(metrics$Spearman_ARG_MGE,y+.10,pch=16,col='#C66427'); points(metrics$Spearman_ARG_Taxonomy,y-.10,pch=17,col='#794BA1'); panel('b')
par(mar=rep(0,4)); plot.new()
legend('center',c('Adjusted Rand index','Mean silhouette','ARG-MGE','ARG-taxonomy'),col=c('#3B6589','#B7533C','#C66427','#794BA1'),pch=c(16,17,16,17),ncol=2,bty='n',cex=.86)
close_plot()

ordination_source <- do.call(rbind, lapply(names(list(ARG=arg_ord, MGE=mge_ord, Taxonomy=tax_ord)), function(n) {
  o <- list(ARG=arg_ord, MGE=mge_ord, Taxonomy=tax_ord)[[n]]
  data.frame(sample_meta, profile=n, PCoA1=o$scores[,1], PCoA2=o$scores[,2], axis1_percent=o$percent[1], axis2_percent=o$percent[2])
}))
export(ordination_source, 'Supp_FigS5_source')
output(supp_dir, 'Supp_FigS5-reviewer2', 8.9, 3.95)
layout(rbind(c(1,2,3),c(4,4,4)), heights = c(1,.24))
par(mar=c(3.3,3.05,1.65,.75))
ordination_points(arg_ord, 'ARG genes'); ordination_points(mge_ord, 'MGE markers'); ordination_points(tax_ord, 'Taxonomic species')
par(mar=rep(0,4)); plot.new(); environment_legend(); close_plot()

# Same column order across domains. Each row uses the domain share in the full library profile.
order_samples <- order(site_type, campaign, ids)
output(supp_dir, 'Supp_FigS6-reviewer2', 8.9, 7.2)
layout(rbind(c(1,1),c(2,2),c(3,3),c(4,5)), heights=c(1,1,1,.32))
heat <- function(matrix, domain, draw_labels = FALSE) {
  share <- relative(matrix)
  chosen <- head(order(colMeans(share), decreasing=TRUE), 10)
  share <- share[order_samples, rev(chosen), drop=FALSE]
  labels <- sub('^s__', '', colnames(share)); labels <- gsub('_', ' ', labels)
  par(mar=c(if(draw_labels) 3.35 else .5,10.4,1.45,.35))
  z <- log10(pmax(share,1e-5))
  fill <- hcl.colors(40,'YlGnBu', rev=TRUE)
  image(seq_along(ids), seq_len(ncol(share)), z, col=fill, zlim=c(-5,0), axes=FALSE, xlab='', ylab='')
  axis(2,at=seq_len(ncol(share)),labels=labels,las=1,tick=FALSE,cex.axis=.67)
  breaks <- cumsum(table(site_type)); abline(v=head(breaks,-1)+.5,col='white',lwd=2)
  rect(seq_along(ids)-.5, ncol(share)+.38, seq_along(ids)+.5, ncol(share)+.62,
       col=type_col[site_type[order_samples]],border=NA,xpd=TRUE)
  if (draw_labels) axis(1,at=seq_along(ids),labels=ids[order_samples],las=2,tick=FALSE,cex.axis=.62)
  mtext(domain,side=3,adj=0,line=.46,font=2,cex=.85)
  export(data.frame(sample_id=ids[order_samples], site_type=site_type[order_samples],share,check.names=FALSE),paste0('Supp_FigS6_',domain,'_source'))
}
heat(classes, 'ARG classes'); heat(mge, 'MGE markers'); heat(tax, 'Taxonomic species', TRUE)
par(mar=rep(0,4)); plot.new()
legend('center',types,col=type_col,pch=15,bty='n',ncol=2,cex=.76)
par(mar=c(2.4,1.35,.25,1.35))
image(seq(-5,0,length.out=40),1,matrix(seq(-5,0,length.out=40),ncol=1),col=hcl.colors(40,'YlGnBu',rev=TRUE),axes=FALSE,xlab='',ylab='')
axis(1,at=c(-5,-4,-3,-2,-1,0),labels=c('0.001%','0.01%','0.1%','1%','10%','100%'),cex.axis=.7)
close_plot()

# Matched dimension checks on fixed coordinates, intended as descriptive in-sample fits.
arg_axis <- ordination(bray(classes))$scores
matched <- do.call(rbind,lapply(seq_len(5),function(k) {
  do.call(rbind,lapply(seq_len(5),function(y) {
    data.frame(ARG_axis=y, predictor_axes=k, MGE_R2=summary(lm(arg_axis[,y]~mge_ord$scores[,1:k]))$r.squared,
               Taxonomy_R2=summary(lm(arg_axis[,y]~tax_ord$scores[,1:k]))$r.squared)
  }))
}))
export(matched,'Supp_FigS3_source')
output(supp_dir,'Supp_FigS3-reviewer2', 8.6, 3.1)
layout(rbind(c(1,2,3,4,5),c(6,6,6,6,6)),heights=c(1,.24))
par(mar=c(3.2,2.55,1.25,.36),mgp=c(1.45,.43,0))
for (axis in 1:5) {
  d <- matched[matched$ARG_axis==axis,]
  plot(d$predictor_axes,d$MGE_R2,ylim=c(0,1),xlab='',ylab=if(axis==1)'In-sample R squared' else '',
       main=paste('ARG axis',axis),col='#C66427',pch=16,type='o',cex.main=.8,xaxt='n')
  axis(1,1:5); lines(d$predictor_axes,d$Taxonomy_R2,col='#794BA1',pch=17,type='o')
}
par(mar=rep(0,4)); plot.new(); text(.5,.85,'Number of predictor PCoA axes',cex=.84)
legend('bottom',c('MGE','Taxonomy'),col=c('#C66427','#794BA1'),pch=c(16,17),lty=1,bty='n',horiz=TRUE,cex=.84)
close_plot()

qc_archive <- read.delim(file.path(repo, 'structural_analysis', 'outputs', 'q24_envfit_continuous.tsv'))
stopifnot(nrow(qc_archive) == 6, abs(qc_archive$r2[qc_archive$variable == 'filter_retention_rate'] - .7312) < .0001)
qc_archive$label <- c('Input reads', 'Estimated 16S copies', 'Estimated genome equivalents', 'GC content',
                      'Mean read quality', 'ARG alignment-filter pass fraction')
export(qc_archive, 'ED_Fig1_panelb_source')
export(as.data.frame(table(site_type,campaign)), 'ED_Fig1_panela_source')
qc_samples <- read.delim(file.path(repo,'structural_analysis','outputs','q24_ordination_coordinates.tsv'))
qc_samples <- qc_samples[match(ids,qc_samples$sample_id), ]
stopifnot(identical(qc_samples$sample_id,ids), all(is.finite(qc_samples$filter_retention_rate)))
pass <- qc_samples$filter_retention_rate
qc_plot <- data.frame(sample_meta, ARG_alignment_filter_pass_fraction=pass,
                      ARG_copies_per_estimated_genome_equivalent=arg_total,
                      MGE_marker_copies_per_estimated_genome_equivalent=mge_total)
export(qc_plot, 'ED_Fig1_panelcd_source')
qc_fit <- c(ARG=cor(pass,arg_total,method='spearman'),MGE=cor(pass,mge_total,method='spearman'),
            ARG_PCoA_fit_R2=summary(lm(pass~arg_ord$scores[,1:2]))$r.squared)
export(data.frame(statistic=names(qc_fit),estimate=unname(qc_fit)), 'Environmental_alignment_QC_summaries')
print(qc_fit)
output(file.path(revision,'supplementary_extended','figures_extended_data'), 'ED_Fig1-reviewer2', 8.9, 5.9)
layout(rbind(c(1,2),c(3,4),c(5,5)),widths=c(1,1.35),heights=c(1,1,.18))
par(mar=c(3.4,4.1,1.25,.6))
counts <- table(site_type,campaign)[,c('Y1','P4')]
mids <- barplot(counts, col=type_col, border=NA, ylim=c(0,28), ylab='Environmental samples')
legend('topright',types,fill=type_col,border=NA,bty='n',cex=.66); panel('a')
par(mar=c(3.4,11.8,1.25,.35))
positions <- barplot(qc_archive$r2, horiz=TRUE, names.arg=qc_archive$label, las=1,
                     xlim=c(0,.9), cex.names=.70, col=c(rep('#D3D9DF',5),'#476B95'),border=NA,
                     xlab='Fit to ARG NMDS (R squared)')
panel('b')
for (i in 1:2) {
  par(mar=c(3.4,4.4,1.25,.6))
  plot(100*pass,list(arg_total,mge_total)[[i]],col=type_col[site_type],pch=symbols,
       xlab='ARG alignment-filter pass fraction (%)',
       ylab=c('ARG copies per genome equivalent','MGE marker copies per genome equivalent')[i],cex.lab=.77)
  legend('topleft',legend=sprintf('Spearman rho = %.2f',qc_fit[i]),bty='n',cex=.78)
  panel(c('c','d')[i])
}
par(mar=rep(0,4)); plot.new(); environment_legend(); close_plot()
