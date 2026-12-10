###############################################################################
# 10_figure_tables.R -- the tables behind Figures 1-4 and fig. S1, and the learning curves of fig. S4
#
# Computes the tables the figures are drawn from and writes them as CSV; it draws nothing.
#   Figure 1   every count in the figure, with the file and the rule it comes from
#   Figure 2   agreement between UAV and satellite plot means (squared Pearson correlation) of each band and index on each
#              of the nine date pairs, over the modeled plots and within each row spacing; its mean and SE over the pairs;
#              the plots shown in panel A; the plot means of panels B (NIR) and C (NDRE)
#   Figure 3   observed, UAV-predicted and satellite-predicted peak LAI and yield of the plots of the 76-cm block of each
#              field, by the cell of the plot grid that each plot fills
#   Figure 4   stack R2 within 38-cm and within 76-cm rows, and the gain between them, per site, platform and trait;
#              observed and held-out predicted value of each plot, and their correlation per site, sensor, trait and
#              row spacing
#   fig. S1    seasonal course of the four shared bands and the 12 vegetation indices: median over the modeled plots on
#              each date, bands also scaled to the range of their sensor
#   fig. S4    learning curves of ridge regression, and the gain from 75% to 100% of the training plots
#
# INPUTS (read only)
#   results/prediction/plot_accounting/, single_date_accuracy/, pixel_size/, stacking/, repeatability/, site_transfer/,
#     covariates/                                       written by the analysis scripts of code/prediction (run first)
#   data/metadata/Soybean_LAI_Yield.csv, LAI_DAP_reference.csv; data/model_inputs/ (feature names);
#   data/processed/<DATASET>_harmonized.csv
#   figures/prediction/Figure2/sources/                UAV-satellite aligned plot tables and agreement tables;
#                                                      panelA/plots_shown.csv; panelA/grids/ (plot outlines)
#   figures/prediction/Figure3/field_maps/*/*.gpkg     plot grids of the 76-cm blocks
#   outputs/learning_curve/*_summary.csv               learning curves of ridge regression
#
# OUTPUTS
#   figures/prediction/Figure1/Fig1_numbers.csv
#   figures/prediction/Figure2/data/agreement_per_pair.csv, agreement_means.csv, agreement_within_spacing.csv,
#     panelA_plots.csv, scatter_points.csv
#   figures/prediction/Figure3/data/fieldmap_plots.csv
#   figures/prediction/Figure4/data/within_spacing_gain.csv, observed_predicted_plots.csv, observed_predicted_r.csv
#   figures/prediction/Supplementary/FigS1/data/seasonal_profiles.csv
#   results/prediction/single_date_accuracy/learning_curves_ridge.csv, learning_curves_ridge_plateau.csv
#   Yield in t ha-1 in the Figure 3 and Figure 4 tables; RMSE and MAE of yield in the learning curves in kg ha-1
#
# Run from the repository folder, after the analysis scripts (run_all.R runs them in order):
#   Rscript code/prediction/10_figure_tables.R
###############################################################################
.code_dir <- local({                       # works under Rterm -f, Rscript --file=, and sys.source()
  a <- commandArgs(); f <- c(sub("^--file=", "", a[grepl("^--file=", a)]), a[which(a %in% c("-f", "--file")) + 1])
  f <- f[!is.na(f) & nzchar(f) & file.exists(f)]
  if (length(f)) dirname(normalizePath(f[1])) else if (file.exists("code/prediction/00_setup.R")) normalizePath(file.path("code", "prediction")) else normalizePath(".")
})
source(file.path(.code_dir, "00_setup.R"))
suppressPackageStartupMessages(library(sf))                         # plot grids and outlines (Figure 3)
## Each figure's tables are computed in an environment of their own (local), so names do not carry over between figures.

## ---- Figure 1: every count in the figure, with the file and the rule it comes from ----------------------------------------
local({
  D <- fig_dir("Figure1")
  rd <- function(block, f) read.csv(file.path(ROOT, "results", "prediction", block, f), stringsAsFactors = FALSE, check.names = FALSE)
  CARD <- data.frame(item = character(), value = character(), source = character(), rule = character(), stringsAsFactors = FALSE)
  put <- function(item, value, source, rule) { CARD[nrow(CARD) + 1, ] <<- list(item, as.character(value), source, rule); invisible(value) }

  ## lines, plots, row spacings, LAI dates
  acc_p <- rd("plot_accounting", "accounting_plots.csv"); acc_t <- rd("plot_accounting", "accounting_genotypes_total.csv")
  f_acc <- "results/prediction/plot_accounting/accounting_plots.csv"
  put("lines", acc_t$nil_lines_union, "results/prediction/plot_accounting/accounting_genotypes_total.csv", "nil_lines_union: distinct near-isogenic lines over both sites")
  put("lines_both_sites", acc_t$nil_lines_both_sites, "results/prediction/plot_accounting/accounting_genotypes_total.csv", "nil_lines_both_sites")
  plots <- sapply(c("SF", "EF"), function(s) c(lai = acc_p$modeled_plots_peak_lai[acc_p$location == s], yld = acc_p$modeled_plots_yield[acc_p$location == s]))
  for (s in c("SF", "EF")) {
    put(paste0("plots_peak_lai_", s), plots["lai", s], f_acc, "modeled_plots_peak_lai")
    put(paste0("plots_yield_", s), plots["yld", s], f_acc, "modeled_plots_yield")
  }
  put("row_spacings_cm", "38 and 76", f_acc, "plots_spacing_15in / plots_spacing_30in (15 in = 38 cm, 30 in = 76 cm)")
  stopifnot(all(acc_p$plots_spacing_15in > 0), all(acc_p$plots_spacing_30in > 0))
  meta <- read.csv(file.path(IN_DATA, "metadata", "Soybean_LAI_Yield.csv"), check.names = FALSE, nrows = 2)
  n_lai <- put("lai_dates", sum(grepl("^LAI_TP", names(meta))), "data/metadata/Soybean_LAI_Yield.csv", "LAI_TP columns (SunScan sampling dates)")

  ## acquisitions and pixel size
  acq <- rd("single_date_accuracy", "acquisition_dates_dap.csv"); nacq <- table(acq$dataset)
  f_acq <- "results/prediction/single_date_accuracy/acquisition_dates_dap.csv"
  put("uav_flights_SF", nacq[["SF_UAV"]], f_acq, "rows per dataset"); put("uav_flights_EF", nacq[["EF_UAV"]], f_acq, "rows per dataset")
  put("satellite_dates_SF", nacq[["SF_SATELLITE"]], f_acq, "rows per dataset"); put("satellite_dates_EF", nacq[["EF_SATELLITE"]], f_acq, "rows per dataset")
  n_acq <- nrow(acq)
  gsd <- rd("pixel_size", "gsd_by_date.csv")                      # pixel size of each acquisition (03_pixel_size.R)
  gs <- range(round(tapply(gsd$gsd_cm_median[gsd$platform == "UAV"], gsd$location[gsd$platform == "UAV"], median), 1))
  put("uav_pixel_size", sprintf("%.1f–%.1f cm pixels", gs[1], gs[2]), "results/prediction/pixel_size/gsd_by_date.csv",
      "median UAV pixel size per site, the smaller and the larger site, one decimal")

  ## features: bands, indices and plot statistics of one date; growth-stage means; temporal statistics
  hdr <- function(...) names(read.csv(file.path(IN_DATA, "model_inputs", ...), nrows = 1, check.names = FALSE))
  h_lai <- hdr("growth_stage_means", "SF_UAV_peak_lai_features.csv"); h_yld <- hdr("growth_stage_means", "SF_UAV_yield_features.csv")
  h_clai <- hdr("growth_stage_means", "SF_COMBINED_peak_lai_features.csv"); h_cyld <- hdr("growth_stage_means", "SF_COMBINED_yield_features.csv")
  h_win <- hdr("growth_stage_windows", "SF_UAV_Reproductive_peak_lai_features.csv")
  veg <- sub("^veg_", "", grep("^veg_", h_lai, value = TRUE))
  vars <- unique(sub("_[^_]+$", "", veg)); stats <- unique(sub("^.*_", "", veg))
  BANDS <- c("Green", "Red", "Red_edge", "NIR")                      # band names as in the feature files
  stopifnot(length(veg) == length(vars) * length(stats), all(BANDS %in% vars))
  n_band <- put("shared_bands", sum(vars %in% BANDS), "data/model_inputs/growth_stage_means/SF_UAV_peak_lai_features.csv", "variables of the veg_ features that are bands")
  put("vegetation_indices", sum(!vars %in% BANDS), "same file", "variables of the veg_ features that are indices")
  put("plot_statistics", length(stats), "same file", paste("suffixes:", paste(stats, collapse = ", ")))
  n_date <- put("features_per_date", length(veg), "same file", "veg_ columns (one growth-stage window = one date's feature set)")
  n_slai <- put("stage_mean_features_peak_lai", sum(grepl("^(veg|repro|mat)_", h_lai)), "data/model_inputs/growth_stage_means/SF_UAV_peak_lai_features.csv", "veg_/repro_/mat_ columns")
  n_syld <- put("stage_mean_features_yield", sum(grepl("^(veg|repro|mat)_", h_yld)), "data/model_inputs/growth_stage_means/SF_UAV_yield_features.csv", "veg_/repro_/mat_ columns")
  n_clai <- put("combined_stage_mean_features_peak_lai", sum(grepl("^(uav|sat)_", h_clai)), "data/model_inputs/growth_stage_means/SF_COMBINED_peak_lai_features.csv", "uav_/sat_ columns")
  n_cyld <- put("combined_stage_mean_features_yield", sum(grepl("^(uav|sat)_", h_cyld)), "data/model_inputs/growth_stage_means/SF_COMBINED_yield_features.csv", "uav_/sat_ columns")
  tstats <- unique(sub("^.*_", "", grep("_gs_", h_win, value = TRUE)))
  n_temp <- put("temporal_statistics_features", length(grep("_gs_", h_win)), "data/model_inputs/growth_stage_windows/SF_UAV_Reproductive_peak_lai_features.csv",
                paste("_gs_ columns; statistics:", paste(tstats, collapse = ", ")))
  stopifnot(n_slai == 3 * n_date, n_syld == 3 * n_date, n_clai == 2 * n_slai, n_cyld == 2 * n_syld, n_temp == length(tstats) * n_date, length(tstats) == 5)

  ## models: algorithms, base learners, repetitions, test share
  sd1 <- rd("single_date_accuracy", "single_date_r2.csv")
  n_alg7 <- put("algorithms_single_date", length(unique(sd1$model)), "results/prediction/single_date_accuracy/single_date_r2.csv", paste("models:", paste(sort(unique(sd1$model)), collapse = ", ")))
  stopifnot(nrow(sd1) == n_acq * n_alg7 * 2, all(sd1$n_reps == 50))
  ph3 <- rd("stacking", "per_rep_r2_long_growth_stage_means.csv")
  base <- setdiff(unique(ph3$model), "stacked_ridge")
  put("base_learners", length(base), "results/prediction/stacking/per_rep_r2_long_growth_stage_means.csv", paste("models:", paste(sort(base), collapse = ", "), "+ stacked_ridge"))
  put("repetitions", length(unique(ph3$rep)), "results/prediction/stacking/per_rep_r2_long_growth_stage_means.csv", "distinct rep")
  ph3$n_plots <- ifelse(ph3$target == "peak_lai", plots["lai", sub("_.*", "", ph3$dataset)], plots["yld", sub("_.*", "", ph3$dataset)])
  tf <- aggregate(cbind(n_test, n_plots) ~ dataset + target, ph3, median); tf <- range(tf$n_test / tf$n_plots)
  stopifnot(tf[1] > 0.13, tf[2] < 0.17)                                  # test sets are 15% of the plots (Methods: 70/15/15)
  put("test_share", sprintf("%.3f to %.3f", tf[1], tf[2]), "results/prediction/stacking/per_rep_r2_long_growth_stage_means.csv", "median n_test / modeled plots per site x target; Methods: 70/15/15 by line")

  ## plot values, recalibration and pooling ranges, growth-stage windows, band limits, LAI sampling dates
  pv <- rd("repeatability", "plots_one_row_per_plot.csv")
  f_pv <- "results/prediction/repeatability/plots_one_row_per_plot.csv"
  for (s in c("SF", "EF")) {                                       # the distributions use exactly the modeled plots
    stopifnot(sum(pv$Location == s & !is.na(pv$peak_lai)) == plots["lai", s], sum(pv$Location == s & !is.na(pv$yield_kg_ha)) == plots["yld", s])
  }
  put("distributions", "peak LAI and yield of the modeled plots", f_pv, "peak_lai, yield_kg_ha by Location; counts equal the modeled plots")
  rvp <- rd("site_transfer", "recalibration_vs_pooling.csv"); k <- range(rvp$k_cal[rvp$target == "peak_lai"])
  put("recalibration_plots_peak_lai", sprintf("%d–%d", k[1], k[2]), "results/prediction/site_transfer/recalibration_vs_pooling.csv", "range of the median k_cal per cell, peak LAI")
  pool <- rd("site_transfer", "pooling_curve.csv"); pr <- range(pool$proportion) * 100
  put("pooling_shares", sprintf("%g–%g%%", pr[1], pr[2]), "results/prediction/site_transfer/pooling_curve.csv", "range of proportion")
  win <- tapply(acq$DAP, acq$stage, range)                         # growth-stage windows as assigned to the acquisitions
  stopifnot(win$Vegetative[2] <= 45, win$Reproductive[1] >= 46, win$Reproductive[2] <= 80, win$Maturity[1] > 80)
  put("stage_windows_DAP", "<= 45, 46-80, > 80", f_acq, "stage of every acquisition lies inside these windows (Methods)")
  BAND_TAB <- data.frame(band = c("Deep blue", "Blue", "Green", "Red", "Red edge", "NIR"),   # spectral order; Methods
                         sat = c("400–450", "450–520", "530–590", "620–690", "700–750", "770–880"),
                         uav = c("–", "–", "560 ± 16", "650 ± 16", "730 ± 16", "860 ± 26"),
                         shared = c(FALSE, FALSE, TRUE, TRUE, TRUE, TRUE), stringsAsFactors = FALSE)
  stopifnot(sum(BAND_TAB$shared) == n_band)
  put("band_limits_nm", paste(paste(BAND_TAB$band, BAND_TAB$sat, BAND_TAB$uav, sep = ": "), collapse = "; "),
      "satellite: data/metadata/satellite_band_order.txt; UAV: DJI Mavic 3M specification", "as stated in the Methods")
  lai_dap <- read.csv(file.path(IN_DATA, "metadata", "LAI_DAP_reference.csv"), stringsAsFactors = FALSE)
  stopifnot(all(table(lai_dap$Location)[c("SF", "EF")] == n_lai))
  put("lai_sampling_DAP", paste(sapply(c("SF", "EF"), function(s) paste0(s, ": ", paste(lai_dap$DAP[lai_dap$Location == s], collapse = ", "))), collapse = "; "),
      "data/metadata/LAI_DAP_reference.csv", "SunScan sampling dates, days after planting")
  lai_raw <- read.csv(file.path(IN_DATA, "metadata", "Soybean_LAI_Yield.csv"), stringsAsFactors = FALSE, check.names = FALSE)
  lai_raw$Plot_ID <- paste(lai_raw$Location, lai_raw$Ortho_ID, sep = "_")       # the plot key of the results tables
  LAI_PLOT <- lapply(c(SF = "SF", EF = "EF"), function(s) {                   # SunScan LAI of the modeled plots, one column per date
    keep <- pv$Plot_ID[pv$Location == s & !is.na(pv$peak_lai)]
    lai_raw[lai_raw$Location == s & lai_raw$Plot_ID %in% keep, paste0("LAI_", lai_dap$Timepoint[lai_dap$Location == s])]
  })
  stopifnot(nrow(LAI_PLOT$SF) == plots["lai", "SF"], nrow(LAI_PLOT$EF) == plots["lai", "EF"])
  put("lai_boxes", sprintf("LAI of the modeled plots at each of the %d sampling dates (SF %d, EF %d plots)", n_lai, nrow(LAI_PLOT$SF), nrow(LAI_PLOT$EF)),
      "data/metadata/Soybean_LAI_Yield.csv (LAI_TP01-10); dates data/metadata/LAI_DAP_reference.csv",
      "plots matched to results/prediction/repeatability/plots_one_row_per_plot.csv by Location and Ortho_ID; Tukey box plots")
  write.csv(CARD, file.path(D, "Fig1_numbers.csv"), row.names = FALSE, fileEncoding = "UTF-8")
  cat("Figure 1:", nrow(CARD), "counts\n")
})

## ---- Figure 2: agreement between UAV and satellite plot means ----------------------------------------------------------------
## Agreement = squared Pearson correlation of the two sensors' plot means on one date pair. Every R2 written is over the modeled
## plots (near-isogenic lines and the primary check; SF 317, EF 233), the plots of Figures 3-6; the 20 secondary-check plots per
## site are not modeled. As a check, the same computation on all plot polygons first reproduces the source tables.
local({
  FD <- fig_dir("Figure2"); SRC <- file.path(FD, "sources"); DD <- file.path(FD, "data"); dir.create(DD, showWarnings = FALSE)
  BAND_KEY <- c(Green = "Green", Red = "Red", "Red edge" = "Red_edge", NIR = "NIR")
  INDICES <- c("NDVI", "GNDVI", "OSAVI", "SAVI", "MSAVI", "CIgreen", "RGRI", "NGRDI", "NDRE", "CIrededge")   # the 10 indices of the source tables
  VARS <- rbind(data.frame(type = "Bands", var = names(BAND_KEY), uav = paste0("MS_", BAND_KEY, "_Mean"), sat = paste0("Satellite_Satellite_", BAND_KEY, "_Mean")),
                data.frame(type = "Indices", var = INDICES, uav = paste0(INDICES, "_MS_Mean"), sat = paste0("Satellite_", INDICES, "_Satellite_Mean")))
  key <- function(x) tolower(gsub("[ _]", "", x))
  r2 <- function(x, y) { ok <- is.finite(x) & is.finite(y); if (sum(ok) < 10) NA_real_ else cor(x[ok], y[ok])^2 }
  SP_LEV <- c("Both spacings", "76-cm rows", "38-cm rows")
  pair_r2 <- function(tabs, sets_fun) do.call(rbind, lapply(names(tabs), function(loc) do.call(rbind, lapply(sort(unique(tabs[[loc]]$DAP)), function(dp) {
    s <- tabs[[loc]][tabs[[loc]]$DAP == dp, ]; sets <- sets_fun(s, loc)
    do.call(rbind, lapply(seq_len(nrow(VARS)), function(j) { v <- VARS[j, ]
      data.frame(location = loc, site = LOCATION_LABEL[[loc]], uav_dap = dp, sat_dap = s$Satellite_DAP[1], type = v$type, variable = v$var,
                 set = names(sets), n = vapply(sets, function(k) sum(k & is.finite(s[[v$uav]]) & is.finite(s[[v$sat]])), 1L),
                 r2 = vapply(sets, function(k) r2(s[[v$uav]][k], s[[v$sat]][k]), 1), stringsAsFactors = FALSE, row.names = NULL)
    }))
  }))))
  AL <- lapply(setNames(LOCATIONS, LOCATIONS), function(loc) {
    a <- read.csv(file.path(SRC, paste0(loc, "_UAV_Satellite_aligned_cleaned.csv")), check.names = FALSE, stringsAsFactors = FALSE)
    a[abs(a$DAP_difference) <= 5, c("Plot_ID", "Line", "DAP", "Satellite_DAP", "DAP_difference", "Spacing", VARS$uav, VARS$sat)]
  })
  ## check: on all plot polygons the computation reproduces the source tables (tolerance 1e-5: the index table was stored with
  ## nine decimals, and the band table differs by up to 6e-6 for red and green at SF DAP 80 and 99)
  src <- pair_r2(AL, function(s, loc) list(all = rep(TRUE, nrow(s))))
  lb <- read.csv(file.path(SRC, "all_correlations_summary.csv")); li <- read.csv(file.path(SRC, "all_index_correlations_summary.csv"))
  leg <- rbind(data.frame(location = lb$Location, k = key(lb$Band), uav_dap = lb$DAP, n_src = lb$N_obs, r2_src = lb$R_squared),
               data.frame(location = li$Location, k = key(li$Index), uav_dap = li$DAP, n_src = li$N_obs, r2_src = li$R_squared))
  chk <- merge(transform(src, k = key(variable)), leg, by = c("location", "k", "uav_dap"))
  cm <- read.csv(file.path(SRC, "Combined_R2_summary_statistics.csv"))
  chk2 <- merge(transform(aggregate(r2 ~ variable, src, mean), k = key(variable)), transform(cm, k = key(Variable)), by = "k")
  stopifnot(nrow(chk) == nrow(src), max(abs(chk$r2 - chk$r2_src)) < 1e-5, all(chk$n == chk$n_src), nrow(chk2) == nrow(VARS), max(abs(chk2$r2 - chk2$mean_R2)) < 1e-5)
  ## the figure: modeled plots; panel D = the mean over the nine date pairs (both spacings), panel E = the same within each spacing
  MOD_IDS <- unique(read.csv(file.path(res_dir("plot_accounting"), "modeled_plot_ids.csv"))$Plot_ID)
  ALM <- lapply(setNames(LOCATIONS, LOCATIONS), function(loc) AL[[loc]][paste0(loc, "_", AL[[loc]]$Plot_ID) %in% MOD_IDS, ])
  PP <- pair_r2(ALM, function(s, loc) setNames(list(rep(TRUE, nrow(s)), s$Spacing == 30, s$Spacing == 15), SP_LEV)); names(PP)[names(PP) == "set"] <- "spacing"
  stopifnot(length(unique(paste(PP$location, PP$uav_dap))) == 9)
  mse <- function(x) c(m = mean(x), se = sd(x) / sqrt(length(x)))
  DSE <- do.call(data.frame, aggregate(r2 ~ type + variable, PP[PP$spacing == SP_LEV[1], ], mse)); names(DSE) <- sub("^r2\\.", "", names(DSE))
  VAR_LEV <- unlist(lapply(c("Bands", "Indices"), function(t) { d <- DSE[DSE$type == t, ]; d$variable[order(-d$m)] }))   # high to low
  WSE <- do.call(data.frame, aggregate(r2 ~ type + variable + spacing, PP[PP$spacing != SP_LEV[1], ], mse)); names(WSE) <- sub("^r2\\.", "", names(WSE))
  DSE$variable <- factor(DSE$variable, levels = VAR_LEV); WSE$variable <- factor(WSE$variable, levels = VAR_LEV); WSE$spacing <- factor(WSE$spacing, levels = SP_LEV[2:3])
  write.csv(PP, file.path(DD, "agreement_per_pair.csv"), row.names = FALSE)
  write.csv(DSE[order(DSE$variable), ], file.path(DD, "agreement_means.csv"), row.names = FALSE)
  write.csv(WSE[order(WSE$variable, WSE$spacing), ], file.path(DD, "agreement_within_spacing.csv"), row.names = FALSE)
  cat(sprintf("Figure 2: source tables reproduced on all polygons (max |dR2| %.1e); modeled plots: %s\n", max(abs(chk$r2 - chk$r2_src)),
              paste(sprintf("%s %.2f", DSE$variable[order(DSE$variable)], DSE$m[order(DSE$variable)]), collapse = ", ")))

  ## A: the plots shown, a 76-cm and a 38-cm plot per site, UAV 23 Aug and satellite 22 Aug
  SHOWN <- read.csv(file.path(SRC, "panelA", "plots_shown.csv")); ASET <- "aug"
  write.csv(SHOWN[SHOWN$set == ASET, ], file.path(DD, "panelA_plots.csv"), row.names = FALSE)

  ## B-C: UAV and satellite plot means of NIR and NDRE on one date pair per site (UAV DAP 52 at SoyFACE, 58 at the Energy Farm)
  SC <- data.frame(location = c("SF", "EF"), uav_dap = c(52, 58))
  sc_rows <- lapply(seq_len(nrow(SC)), function(i) { loc <- SC$location[i]; ALM[[loc]][ALM[[loc]]$DAP == SC$uav_dap[i], ] })
  sc_data <- function(var) do.call(rbind, lapply(seq_len(nrow(SC)), function(i) {
    v <- VARS[VARS$var == var, ]; s <- sc_rows[[i]]
    d <- data.frame(site = LOCATION_LABEL[[SC$location[i]]], variable = var, Plot_ID = paste0(SC$location[i], "_", s$Plot_ID),
                    uav_dap = s$DAP, sat_dap = s$Satellite_DAP, uav = s[[v$uav]], satellite = s[[v$sat]])
    d[is.finite(d$uav) & is.finite(d$satellite), ]
  }))
  write.csv(rbind(sc_data("NIR"), sc_data("NDRE")), file.path(DD, "scatter_points.csv"), row.names = FALSE)
})

## ---- Figure 3 (E-F): observed and predicted values of the plots of the 76-cm block of each field ----------------------------
## A cell of the plot grid takes the plot whose extraction outline has its center inside the cell (the grid numbers plots down
## each column, the pipeline across each range), and every matched plot must be a 76-cm plot. Predictions: the stack's
## out-of-sample predictions averaged over the repetitions in which a plot was in the test set (07_covariates.R; the values of
## Figure 4). NA: no plot, or no held-out prediction. Yield in t ha-1.
local({
  FD <- fig_dir("Figure3")
  PL <- read.csv(file.path(ROOT, "results", "prediction", "covariates", "plot_level_predictions_growth_stage_means.csv"), stringsAsFactors = FALSE)
  PL <- PL[PL$model == STACK_NAME & !grepl("COMBINED", PL$dataset), ]
  FMAP <- file.path(ROOT, "figures", "prediction", "Figure3", "field_maps")              # plot grids of the 76-cm blocks
  OUTL <- file.path(fig_dir("Figure2"), "sources", "panelA", "grids")                     # plot outlines of each acquisition
  FIELD <- list(SF = list(grid = file.path(FMAP, "SF-7-26-24-UAV", "Grid_SF_30_in.gpkg"), outlines = "SF_UAV_7-26-24"),
                EF = list(grid = file.path(FMAP, "EF-7-27-24-UAV", "GRID_EF.gpkg"), outlines = "EF_UAV_7-27-24"))
  field_cells <- function(loc) {                                     # grid cell -> row of the outline file (= the pipeline's plot number)
    x <- FIELD[[loc]]
    g <- st_transform(st_read(x$grid, quiet = TRUE), 32616)
    o <- st_transform(st_read(list.files(file.path(OUTL, x$outlines), "[.]shp$", full.names = TRUE)[1], quiet = TRUE), 32616)
    hit <- vapply(st_within(st_centroid(st_geometry(o)), st_geometry(g)), function(h) if (length(h)) h[1] else NA_integer_, 1L)    # the cell holding each outline's center
    stopifnot(!anyDuplicated(hit[!is.na(hit)]))
    data.frame(cell = seq_len(nrow(g)), plot = match(seq_len(nrow(g)), hit))
  }
  FC <- lapply(setNames(names(FIELD), names(FIELD)), field_cells)
  SOURCES <- c("Observed", "UAV prediction", "Satellite prediction")
  FM <- do.call(rbind, lapply(names(TARGET_LABEL), function(tg) do.call(rbind, lapply(names(FIELD), function(loc) {
    cs <- FC[[loc]]; k <- if (tg == "yield") 1e-3 else 1              # yield in t/ha
    get <- function(sensor) { p <- PL[PL$dataset == paste0(loc, "_", sensor) & PL$target == tg, ]; p[match(paste0(loc, "_", cs$plot), p$Plot_ID), ] }
    u <- get("UAV"); v <- get("SATELLITE"); ok <- !is.na(u$predicted) & !is.na(v$predicted)
    stopifnot(all(ok == !is.na(u$predicted)), all(u$Spacing[ok] == 30))      # both sensors predict the same plots; the block is all 76-cm rows
    data.frame(location = loc, target = tg, cell = cs$cell, plot = cs$plot, source = rep(SOURCES, each = nrow(cs)),
               value = c(ifelse(ok, u$observed, NA), ifelse(ok, u$predicted, NA), ifelse(ok, v$predicted, NA)) * k)
  }))))
  dir.create(file.path(FD, "data"), showWarnings = FALSE); write.csv(FM, file.path(FD, "data", "fieldmap_plots.csv"), row.names = FALSE)
  cat("Figure 3:", nrow(FM), "rows\n")
})

## ---- Figure 4 (B-C): accuracy within one row spacing; observed against held-out predicted values ---------------------------
## B: within-spacing R2 of the stack, 38 vs 76 cm rows, per site x platform and trait, and the gain (76 cm minus 38 cm); each R2
## is calculated once, so the gains have no interval. C: observed and held-out predicted value of each plot (UAV and satellite;
## yield in t ha-1) and their correlation r per site, sensor, trait and row spacing.
local({
  FD <- fig_dir("Figure4"); dir.create(file.path(FD, "data"), showWarnings = FALSE)
  W <- read.csv(file.path(ROOT, "results", "prediction", "covariates", "within_spacing_growth_stage_means.csv"), stringsAsFactors = FALSE)
  W <- W[W$model == STACK_NAME, ]
  W$site <- factor(LOCATION_LABEL[sub("_.*", "", W$dataset)], levels = LOCATION_LABEL)            # the factor levels set the
  W$platform <- factor(PLATFORM_LABEL[sub(".*_", "", W$dataset)], levels = rev(PLATFORM_LABEL))   # row order of the table
  W$trait <- factor(TARGET_LABEL[W$target], levels = TARGET_LABEL)
  W$spacing <- factor(ifelse(W$spacing_in == 15, "38 cm rows", "76 cm rows"), levels = c("38 cm rows", "76 cm rows"))
  stopifnot(nrow(W) == 24)
  WG <- do.call(rbind, lapply(split(W, list(W$site, W$platform, W$trait), drop = TRUE), function(s) {
    a <- s$R2_within[s$spacing == "38 cm rows"]; b <- s$R2_within[s$spacing == "76 cm rows"]
    data.frame(site = s$site[1], platform = s$platform[1], trait = s$trait[1], R2_38cm = a, R2_76cm = b, gain = b - a)
  }))
  stopifnot(nrow(WG) == 12)
  write.csv(WG[, c("site", "platform", "trait", "R2_38cm", "R2_76cm", "gain")], file.path(FD, "data", "within_spacing_gain.csv"), row.names = FALSE)

  PL <- read.csv(file.path(ROOT, "results", "prediction", "covariates", "plot_level_predictions_growth_stage_means.csv"), stringsAsFactors = FALSE)
  PL <- PL[PL$model == STACK_NAME & !grepl("COMBINED", PL$dataset), ]
  guard <- merge(do.call(rbind, lapply(split(PL, list(PL$dataset, PL$target, PL$Spacing), drop = TRUE), function(s)
                   data.frame(dataset = s$dataset[1], target = s$target[1], spacing_in = s$Spacing[1], r2 = r2_fn(s$observed, s$predicted)))), W)
  stopifnot(nrow(guard) == 16, max(abs(guard$r2 - guard$R2_within)) < 1e-9)   # the plot values reproduce the within-spacing R2
  PL$site <- factor(LOCATION_LABEL[PL$Location], levels = LOCATION_LABEL)
  PL$sensor <- factor(ifelse(grepl("SATELLITE", PL$dataset), "Satellite", "UAV"), levels = c("UAV", "Satellite"))
  PL$spacing <- factor(ifelse(PL$Spacing == 15, "38 cm rows", "76 cm rows"), levels = c("38 cm rows", "76 cm rows"))
  PL$k <- ifelse(PL$target == "yield", 1e-3, 1); PL$obs <- PL$observed * PL$k; PL$pred <- PL$predicted * PL$k     # yield in t/ha
  write.csv(PL[, c("site", "sensor", "target", "Plot_ID", "spacing", "n_reps_in_test", "obs", "pred")], file.path(FD, "data", "observed_predicted_plots.csv"), row.names = FALSE)
  SC_R <- do.call(rbind, lapply(split(PL, list(PL$site, PL$sensor, PL$target, PL$spacing), drop = TRUE), function(s)
    data.frame(site = s$site[1], sensor = s$sensor[1], target = s$target[1], spacing = s$spacing[1], n = nrow(s), r = cor(s$obs, s$pred))))
  write.csv(SC_R[, c("site", "sensor", "target", "spacing", "n", "r")], file.path(FD, "data", "observed_predicted_r.csv"), row.names = FALSE)
  cat("Figure 4:", nrow(WG), "spacing gains,", nrow(PL), "plot predictions,", nrow(SC_R), "correlations\n")
})

## ---- fig. S1: seasonal course of the bands and indices ---------------------------------------------------------------------
## Median over the modeled plots of the plot means on each acquisition date. The two sensors deliver bands in different units,
## so each band is also scaled to its sensor's range (value: 0 = the lowest date median of either site, 1 = the highest);
## indices are unit-free and kept as computed.
local({
  FD <- fig_dir("Supplementary")
  MOD <- unique(read.csv(file.path(res_dir("plot_accounting"), "modeled_plot_ids.csv"), stringsAsFactors = FALSE)$Plot_ID)
  DS4 <- c("SF_UAV", "SF_SATELLITE", "EF_UAV", "EF_SATELLITE")
  BANDS <- c(Green = "Green_Mean", Red = "Red_Mean", `Red edge` = "Red_edge_Mean", NIR = "NIR_Mean")
  INDICES <- c("NDVI", "GNDVI", "NDRE", "SAVI", "OSAVI", "MSAVI", "NGRDI", "MTCI", "CIgreen", "CIrededge", "RGRI", "NDWI")   # Table S2 order
  VARS <- c(BANDS, setNames(paste0(INDICES, "_Mean"), INDICES))
  P <- do.call(rbind, lapply(DS4, function(ds) {
    h <- read.csv(file.path(IN_DATA, "processed", paste0(ds, "_harmonized.csv")), stringsAsFactors = FALSE, check.names = FALSE)
    stopifnot(all(VARS %in% names(h)))
    h <- h[h$Plot_ID %in% MOD, ]
    do.call(rbind, lapply(names(VARS), function(v) {
      s <- split(h[[VARS[[v]]]], h$DAP)
      data.frame(dataset = ds, variable = v, DAP = as.numeric(names(s)), median = vapply(s, median, 1, na.rm = TRUE),
                 n_plots = vapply(s, function(x) sum(!is.na(x)), 1L), stringsAsFactors = FALSE, row.names = NULL)
    }))
  }))
  P$sensor <- sub(".*_", "", P$dataset); P$is_band <- P$variable %in% names(BANDS)
  P$value <- P$median
  for (k in split(seq_len(nrow(P))[P$is_band], paste(P$sensor, P$variable)[P$is_band])) {
    r <- range(P$median[k]); P$value[k] <- (P$median[k] - r[1]) / diff(r) }
  stopifnot(!anyNA(P$value), nrow(unique(P[, c("dataset", "DAP")])) == 26 + 6 + 11 + 6)          # every acquisition, all 16 variables
  dir.create(file.path(FD, "FigS1", "data"), recursive = TRUE, showWarnings = FALSE)
  write.csv(P[, c("dataset", "variable", "DAP", "n_plots", "median", "value")], file.path(FD, "FigS1", "data", "seasonal_profiles.csv"), row.names = FALSE)
  cat("fig. S1:", nrow(P), "date medians\n")
})

## ---- fig. S4: learning curves of ridge regression ----------------------------------------------------------------------------
local({
  lcf <- list.files(file.path(IN_LC), pattern = "_summary\\.csv$", full.names = TRUE)
  LC <- do.call(rbind, lapply(lcf, read.csv, stringsAsFactors = FALSE))
  ## the pipeline's r2_ci_lo / r2_ci_hi are the 2.5th / 97.5th percentiles over the 50 repetitions (run_learning_curve.R), not a CI
  names(LC)[names(LC) == "r2_ci_lo"] <- "r2_p025"; names(LC)[names(LC) == "r2_ci_hi"] <- "r2_p975"
  LC <- yield_to_kg_ha(LC, c("rmse_median", "mae_median")); LC$rmse_mae_unit <- unname(UNIT_LABEL[LC$target])   # yield bu/ac -> kg/ha
  write.csv(LC, file.path(res_dir("single_date_accuracy"), "learning_curves_ridge.csv"), row.names = FALSE)
  ## plateau: median test R2 at 75% and 100% of the training plots
  LP <- do.call(rbind, lapply(split(LC, list(LC$dataset, LC$target), drop = TRUE), function(s)
    data.frame(dataset = s$dataset[1], target = s$target[1], r2_median_75 = s$r2_median[s$fraction == 0.75], r2_median_100 = s$r2_median[s$fraction == 1],
               gain_75_to_100 = s$r2_median[s$fraction == 1] - s$r2_median[s$fraction == 0.75], n_train_100 = s$n_train_median[s$fraction == 1], stringsAsFactors = FALSE)))
  write.csv(LP, file.path(res_dir("single_date_accuracy"), "learning_curves_ridge_plateau.csv"), row.names = FALSE)
  cat("fig. S4:", nrow(LC), "learning-curve points\n")
})
cat("Figure tables written.\n")
