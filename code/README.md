# Code

Run the scripts in `prediction/` and `genetics/` from the repository folder (the one that holds `code/`, `data/` and
`outputs/`), or set the environment variable `RS_ROOT` to that folder. The imagery pipeline runs from its own folder
(see its README). Each script's header says what it reads and writes. The repository has
no figure-drawing code: `figures/README.md` lists the tables each figure is drawn from.

| Folder | What it does |
|---|---|
| `imagery_pipeline/` | from the orthomosaics to plot features and model outputs (`data/`, `outputs/`); run on a computing cluster, see its README |
| `prediction/` | accuracy of the UAV and satellite models, repeatability, transfer between sites; the result tables, figure tables and supplementary tables of the prediction paper |
| `genetics/` | multi-date proxy, line BLUPs and heritability, association scans and marker effects; the result tables and figure tables of the genetics paper |


## Prediction paper

    Rscript code/prediction/run_all.R

runs the numbered scripts in order in a few minutes, and Python writes the Word tables. `00_setup.R` holds the
shared paths, metrics and constants that every script loads.

| Script | Writes |
|---|---|
| `01_plot_accounting.R` | `results/prediction/plot_accounting/`: plots and lines in each analysis |
| `02_descriptive.R` | `results/prediction/descriptive/`: trait distributions, pixels per plot, agreement between the sensors |
| `03_pixel_size.R` | `results/prediction/pixel_size/`: pixel size of every acquisition |
| `04_single_date_accuracy.R` | `results/prediction/single_date_accuracy/`: accuracy on single dates |
| `05_growth_windows.R` | `results/prediction/growth_windows/`: growth-stage windows against all dates |
| `06_stacking.R` | `results/prediction/stacking/`: stacked ensemble against single algorithms; UAV against satellite |
| `07_covariates.R` | `results/prediction/covariates/`: imagery beyond row spacing and leaf type; plot-level predictions |
| `08_repeatability.R` | `results/prediction/repeatability/`: repeatability among the plots of a line |
| `09_site_transfer.R` | `results/prediction/site_transfer/`: transfer between the sites, recalibration, pooling curve |
| `10_figure_tables.R` | the tables behind Figures 1-4 and fig. S1 (`figures/prediction/`) and the learning-curve tables (`results/prediction/single_date_accuracy/`) |
| `11_tables_s1_s3.R`, `12_table_s2.R` | Tables S1-S3 (`figures/prediction/Supplementary/`) |
| `13_supplementary_data.R`, `14_supplementary_tables_docx.py` | `results/prediction/supplementary/` (Excel workbook, Word tables) |

`agreement_tables.R` recomputes the UAV-satellite agreement tables in `figures/prediction/Figure2/sources/` from the
aligned plot tables in the same folder. `run_all.R` does not run it (see Notes).


## Genetics paper

Run in this order:

1. `genetics/1_multi_date_proxy/build_input_matrices.R`, then `multi_date_proxy.R` (50 repeats on 11 parallel workers)
2. `genetics/2_blups_heritability/proxy_blups.R` and `variance_decomposition_peak_lai.R`
3. `genetics/2_blups_heritability/single_date_blups.R` (line BLUPs of every single-date prediction)
4. `genetics/3_gwas/single_date_scans.R`, six runs with the arguments `SF UAV`, `SF SATELLITE`, `EF UAV`, `EF SATELLITE`,
   `BOTH UAV` and `BOTH SATELLITE`
5. `genetics/3_gwas/ld_analysis.R`, then `ld_blocks.R`
6. `genetics/3_gwas/ensemble_gwas.R` (the nine scans of the paper) and `genetics/4_marker_effects/marker_effect_concordance.R`
7. `genetics/4_marker_effects/variance_explained.R`, `pooled_markers.R`, `marker_recurrence.R`, `detection_floor.R`
8. `genetics/3_gwas/leafshape_gwas.R` (scan of the leaflet length:width ratio) and
   `genetics/5_figure_tables/figure_tables.R`

Every step can also be run on its own, because the outputs of the earlier steps are included in `results/genetics/`.


## Software

- Analyses: R 4.6.1 with lme4, rrBLUP, glmnet, terra, sf, openxlsx and tidyverse (dplyr, tidyr); Python 3 with
  python-docx for the Word tables.
- Imagery pipeline: R 4.4.0 on the cluster, except for the growth-stage-mean and site-transfer models of peak LAI,
  which ran in R 4.6.1. The packages are listed in `imagery_pipeline/config/packages.R`.


## Notes

- `prediction/agreement_tables.R` recomputes the three UAV-satellite agreement tables of Figure 2 of the prediction
  paper. It reproduces the vegetation-index table exactly and the SoyFACE band correlations to about six significant
  digits, because the stored SoyFACE input table is rounded.
