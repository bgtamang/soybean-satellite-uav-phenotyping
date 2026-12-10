# Figures

The repository holds the tables each figure of the two papers is drawn from, not the drawing code or the images.
Tables written only for a figure are in this folder (by `code/prediction/10_figure_tables.R` and
`code/genetics/5_figure_tables/figure_tables.R`), and the others are result tables.

**Prediction paper** (`results/prediction/` is shortened to `r/`, `figures/prediction/` to `f/`)

| Figure | Tables |
|---|---|
| 1 | `f/Figure1/Fig1_numbers.csv` (the counts shown), `r/repeatability/plots_one_row_per_plot.csv`, `r/single_date_accuracy/acquisition_dates_dap.csv`, `data/metadata/Soybean_LAI_Yield.csv`, `data/metadata/LAI_DAP_reference.csv` |
| 2 | `f/Figure2/data/` (agreement between the sensors per date pair, means, within row spacing, the plots of panel A, scatter points) |
| 3 | `r/single_date_accuracy/single_date_best_per_date.csv`, `r/stacking/stack_vs_fixed_summary_*.csv`, `r/covariates/covariate_test_partitions_summary.csv`, `f/Figure3/data/fieldmap_plots.csv` |
| 4 | `r/repeatability/repeatability.csv`, `r/covariates/within_spacing_growth_stage_means.csv`, `f/Figure4/data/` |
| 5 | `r/growth_windows/window_vs_baseline_best_fixed.csv` |
| 6 | `r/site_transfer/direct_transfer_metrics.csv`, `recalibration_vs_pooling.csv`, `pooling_curve.csv`, `r/repeatability/repeatability.csv` |
| S1 | `f/Supplementary/FigS1/data/seasonal_profiles.csv` |
| S2 | `r/single_date_accuracy/single_date_r2.csv`, `single_date_best_per_date.csv` |
| S3 | `r/stacking/stack_vs_each_algorithm_*.csv` |
| S4 | `r/single_date_accuracy/learning_curves_ridge.csv` |
| S5 | `r/growth_windows/window_vs_baseline.csv` |
| S6 | `r/site_transfer/direct_transfer_metrics.csv` |

Tables S1-S3 are in `f/Supplementary/TableS1/` to `TableS3/` and, as a Word file, with the Supplementary Data workbook
in `r/supplementary/`.

**Genetics paper** (`results/genetics/` is shortened to `r/`)

| Figure | Tables |
|---|---|
| 1 B-D | `data/metadata/Soybean_LAI_Yield.csv`, `data/processed/LAI_DAP_reference.csv`, `data/metadata/Satellite_UAV_DAP_reference.xlsx` |
| 2 | `r/multi_date_proxy/predictions/proxy_R2.csv` and `*_proxies50.csv`, `r/multi_date_proxy/input_matrices/`, `r/proxy_blups/blups_h2_summary.csv` |
| 3 | `r/ensemble_gwas/per_marker/`, `r/ensemble_gwas/ensemble_gwas_summary.csv` |
| 4 | `r/marker_correlation/per_marker_betas.csv` |
| S2 | `figures/genetics/Supplementary/figS2_reflectance_data.csv` |
| S3 | `r/ensemble_gwas/per_marker/` |
| S4 | `r/ensemble_gwas/leafshape_gwas_166.csv` |

Figure 1A and fig. S1 of the genetics paper are not drawn from tables.

Other inputs in `figures/prediction/`:

- `Figure2/sources/`: the aligned UAV and satellite plot tables, the agreement tables computed from them
  (`code/prediction/agreement_tables.R`), and the image crops and plot outlines from which
  `code/prediction/03_pixel_size.R` measures the pixel size
- `Figure3/field_maps/`: the plot grids of the 76-cm blocks
