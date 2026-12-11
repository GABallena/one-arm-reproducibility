# ONE-ARM downstream reproducibility

This repository reproduces the revised downstream analyses from processed,
de-identified metagenomic profiles for 38 environmental samples from the Metro
Manila water transect. It includes the additional 35-sample read-depth analysis.

## Run the analysis

The reference run used R 4.6.2 with `cluster` 2.1.8.3 and Python 3.12.14 with
`pypdf` 6.21.4, `Pillow` 13.0.0 and `reportlab` 4.4.9. Run from the repository root.

```sh
Rscript reviewer2_figures.R processed_inputs .
python compose_reviewer2_figures.py
Rscript read_depth_sensitivity.R processed_inputs source_data
```

The R scripts write figure and source-data outputs locally. The Python script
assembles the figures from newly rendered panels and the small, fixed panel crops
under `figure_components/archived`. Figure 5 and Supplementary Figures S1 and S2
are supplied as fixed artwork from the retained analyses. The archived panel
CSVs supply the numerical inputs read by the figure scripts.

## Data and scope

- `processed_inputs/` contains the processed ARG, MGE and taxonomic profiles,
  the water type and treatment fields used in the analysis, numeric QC inputs,
  and selected archived panel tables. The sample table uses project IDs.
- `source_data/SRA_run_reconciliation.csv` maps the 38 environmental and four
  control libraries to their public run and BioSample accessions. The depth
  check uses one million SRA paired spots as the threshold.
- `source_data/MGE_reference_audit.csv` identifies the exact public reference
  commit and documents the marker ID checks. The raw sequence reads are listed
  in [BioProject PRJNA1441335](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA1441335).
  The reference is available from [MobileGeneticElementDatabase](https://github.com/KatariinaParnanen/MobileGeneticElementDatabase/tree/718f4570cbd891dcf6cec5e349b633a39a28a010).

The executable scope starts from the processed profiles. Exact historical MGE
Stage 2 settings are unavailable. See the manuscript for analytical methods and
the interpretation of the archived results.
