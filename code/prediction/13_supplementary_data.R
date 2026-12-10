###############################################################################
# 13_supplementary_data.R -- the supplementary data workbook
#   results/prediction/supplementary/Supplementary_Data.xlsx: a Contents sheet (article title, list of sheets, abbreviations, definitions,
#   units) and Data S1-S17, each with a title, a short note, readable column names and spelled-out values; one sheet per
#   figure or Results number, in the order the paper first cites them. Row spacing in cm.
# Rounding: 4 decimals; values below 0.1 keep 4 significant digits (UAV band values are about 0.001); P values 3 digits.
###############################################################################
.code_dir <- local({ a <- commandArgs(); f <- c(sub("^--file=", "", a[grepl("^--file=", a)]), a[which(a %in% c("-f", "--file")) + 1]); f <- f[!is.na(f) & nzchar(f) & file.exists(f)]
  if (length(f)) dirname(normalizePath(f[1])) else if (file.exists("code/prediction/00_setup.R")) normalizePath(file.path("code", "prediction")) else normalizePath(".") })
source(file.path(.code_dir, "00_setup.R")); suppressPackageStartupMessages(library(openxlsx))
R2 <- function(...) file.path(ROOT, "results", "prediction", ...)
rd <- function(...) read.csv(R2(...), stringsAsFactors = FALSE)
rdf <- function(...) read.csv(file.path(ROOT, "figures", "prediction", ...), stringsAsFactors = FALSE)
num <- function(d, k = 4) { for (c in names(d)) if (is.numeric(d[[c]])) { x <- d[[c]]
  d[[c]] <- if (grepl("^p_", c)) signif(x, 3) else ifelse(abs(x) < 0.1, signif(x, 4), round(x, k)) }; d }
cm <- function(d) {                                   # row spacing in cm: *_15in / *_30in -> *_38cm / *_76cm; 15 / 30 -> 38 / 76
  names(d) <- sub("15in", "38cm", sub("30in", "76cm", names(d)))
  for (c in intersect(names(d), c("spacing_in", "Spacing"))) { stopifnot(all(d[[c]] %in% c(15, 30)))
    d[[c]] <- ifelse(d[[c]] == 15, 38, 76); names(d)[names(d) == c] <- "spacing_cm" }
  d
}

## ==== 1. the sheets under the analysis column names ===================================================================
ACC <- merge(rd("plot_accounting", "accounting_plots.csv"), rd("plot_accounting", "accounting_genotypes.csv"), by = "location", sort = FALSE)
stopifnot(nrow(ACC) == 2)
PL <- rd("covariates", "plot_level_predictions_growth_stage_means.csv")
PL <- PL[PL$model == "stacked_ridge", c("Location", "dataset", "target", "Plot_ID", "BC3_ID", "Spacing", "Leaf_type", "observed", "predicted", "n_reps_in_test", "unit")]
names(PL)[names(PL) == "Location"] <- "location"; names(PL)[names(PL) == "BC3_ID"] <- "line"; names(PL)[names(PL) == "Leaf_type"] <- "leaf_type"
PL$platform <- sub(".*_", "", PL$dataset)
PL <- PL[order(PL$location, PL$target, PL$platform, PL$Plot_ID), c("location", "platform", "target", "Plot_ID", "line", "Spacing", "leaf_type", "observed", "predicted", "n_reps_in_test", "unit")]
stopifnot(nrow(PL) == 3225, all(PL$unit[PL$target == "yield"] == "kg ha-1"))
AG <- rdf("Figure2", "data", "agreement_per_pair.csv"); stopifnot(nrow(AG) == 9 * 14 * 3)
PR <- rdf("Supplementary", "FigS1", "data", "seasonal_profiles.csv"); names(PR)[names(PR) == "value"] <- "value_plotted"

tabs <- list(
  list(key = "accounting", df = ACC),
  list(key = "dates",      df = rd("single_date_accuracy", "acquisition_dates_dap.csv")),
  list(key = "design",     df = rd("covariates", "covariate_only_baseline.csv")),
  list(key = "agreement",  df = AG),
  list(key = "profiles",   df = PR),
  list(key = "single",     df = rd("single_date_accuracy", "single_date_r2.csv")),
  list(key = "allseason",  df = rbind(rd("stacking", "stack_vs_fixed_summary_growth_stage_means.csv"), rd("stacking", "stack_vs_fixed_summary_whole_season.csv"))),
  list(key = "uavsat",     df = rd("stacking", "uav_vs_satellite_paired.csv")),
  list(key = "yardstick",  df = rd("covariates", "covariate_test_partitions_summary.csv")),
  list(key = "stackgain",  df = rbind(rd("stacking", "stack_vs_each_algorithm_growth_stage_means.csv"), rd("stacking", "stack_vs_each_algorithm_whole_season.csv"))),
  list(key = "plots",      df = PL),
  list(key = "repeat",     df = rd("repeatability", "repeatability.csv")),
  list(key = "within",     df = rd("covariates", "within_spacing_growth_stage_means.csv")),
  list(key = "learning",   df = rd("single_date_accuracy", "learning_curves_ridge.csv")),
  list(key = "window",     df = rd("growth_windows", "window_vs_baseline.csv")),
  list(key = "transfer",   df = rd("site_transfer", "direct_transfer_metrics.csv")),
  list(key = "pooling",    df = rd("site_transfer", "pooling_curve_all_models.csv")))
for (i in seq_along(tabs)) { tabs[[i]]$id <- paste0("Data S", i); tabs[[i]]$df <- num(cm(tabs[[i]]$df)) }
stopifnot(length(tabs) == 17, !any(grepl("15in|30in", unlist(lapply(tabs, function(t) names(t$df))))))
id_of <- function(k) tabs[[which(vapply(tabs, function(t) t$key == k, TRUE))]]$id

## ==== 2. submission form: titles, notes, readable columns and values ============================================================
SITE <- c(SF = "SoyFACE", EF = "Energy Farm"); PLAT <- c(UAV = "UAV", SATELLITE = "Satellite", COMBINED = "Combined")
TRAIT <- c(peak_lai = "Peak LAI", yield = "Yield")
ALG <- c(lasso = "LASSO", ridge = "Ridge", rf = "RF", svm = "SVM", stacked_ridge = "Stack", lm = "Stepwise linear", pls = "PLS", xgboost = "XGBoost")
FEAT <- c(growth_stage_means = "Growth-stage means", whole_season = "Whole-season statistics")
DIR <- c(EF_to_SF = "Energy Farm to SoyFACE", SF_to_EF = "SoyFACE to Energy Farm")
WIN <- c(VEG = "Vegetative only", REPRO = "Reproductive only", MAT = "Maturation only", ALL_560 = "All dates", STAGEMEAN = "Growth-stage means")
STAGE_NAME <- c(Vegetative = "Vegetative", Reproductive = "Reproductive", Maturity = "Maturation")   # the analysis files keep the code "Maturity"
UNIT <- c("m2 m-2" = "m² m⁻²", "kg ha-1" = "kg ha⁻¹")
rc <- function(x, map) { y <- unname(map[as.character(x)]); stopifnot(!anyNA(y)); y }
site_of <- function(ds) rc(sub("_.*", "", ds), SITE); plat_of <- function(ds) rc(sub(".*_", "", ds), PLAT)
R2c <- "R²"; r2c <- "r²"; RHO <- "Spearman ρ"
## spec: named vector, analysis column (or a recoded helper column) -> submission column, in output order
pick <- function(key, d, spec) { stopifnot(all(names(spec) %in% names(d)))
  out <- d[names(spec)]; names(out) <- unname(spec); out }
CI <- c(ci_lo = "95% CI, lower", ci_hi = "95% CI, upper")
clean <- list()
## S1 accounting: one row per item, one column per site
p_by <- function(s) { kv <- strsplit(strsplit(s, "; ", fixed = TRUE)[[1]], "=", fixed = TRUE); setNames(as.numeric(vapply(kv, `[`, "", 2)), vapply(kv, `[`, "", 1)) }
by <- lapply(ACC$trial_plots_by_line, p_by); for (j in seq_along(by)) for (k in c("BC3", "Primary check", "Secondary check 1", "Secondary check 2", "Fill"))
  if (is.na(by[[j]][k])) by[[j]][k] <- 0
A1 <- list(
  c("Plots in the field trial", "trial_plots_total"), c("  near-isogenic line plots", "BC3"), c("  primary check plots (LD11-2170)", "Primary check"),
  c("  secondary check plots", "Secondary check"), c("  fill plots", "Fill"),
  c("Plots in the imagery data set", "harmonized_plots"), c("  without line, row-spacing or leaf-type information", "harmonized_no_metadata"),
  c("  primary check plots (LD11-2170)", "harmonized_check_plots"), c("  near-isogenic line plots", "harmonized_nil_plots"),
  c("  at 38-cm row spacing", "plots_spacing_38cm"), c("  at 76-cm row spacing", "plots_spacing_76cm"),
  c("  with broad leaflets", "plots_broad"), c("  with narrow leaflets", "plots_narrow"),
  c("  without peak LAI", "missing_peak_lai"), c("  without yield", "missing_yield"),
  c("Modeled plots, peak LAI", "modeled_plots_peak_lai"), c("Modeled plots, yield", "modeled_plots_yield"), c("Modeled plots with both traits", "modeled_plots_both"),
  c("Lines, including the primary check", "genotypes_incl_check"), c("Near-isogenic lines", "nil_lines"),
  c("  with peak LAI", "nil_lines_with_peak_lai"), c("  with yield", "nil_lines_with_yield"),
  c("  with two plots", "nil_lines_2plots"), c("  with one plot", "nil_lines_1plot"),
  c("  with broad leaflets", "nil_broad"), c("  with narrow leaflets", "nil_narrow"))
A1D <- tabs[[1]]$df                                                                  # spacing columns already in cm
val1 <- function(col, j) if (col == "Secondary check") sum(by[[j]][c("Secondary check 1", "Secondary check 2")]) else if (col %in% names(by[[j]])) by[[j]][[col]] else {
  stopifnot(col %in% names(A1D)); A1D[[col]][j] }
stopifnot(identical(A1D$location, c("SF", "EF")))
clean$accounting <- data.frame(Item = vapply(A1, `[`, "", 1), SoyFACE = vapply(A1, function(a) val1(a[2], 1), 1), `Energy Farm` = vapply(A1, function(a) val1(a[2], 2), 1),
                               check.names = FALSE, stringsAsFactors = FALSE)
## S2-S17: rows as in the analysis tables, columns renamed
d <- tabs[[2]]$df; d$Site <- site_of(d$dataset); d$Platform <- plat_of(d$dataset); d$Stage <- rc(d$stage, STAGE_NAME)
clean$dates <- pick("dates", d, c(Site = "Site", Platform = "Platform", TP = "Acquisition", date = "Date", DAP = "Days after planting", Stage = "Growth stage"))
d <- tabs[[3]]$df; d$Site <- rc(d$location, SITE); d$Trait <- rc(d$target, TRAIT); d$Unit <- rc(d$mean_unit, UNIT)
clean$design <- pick("design", d, c(Site = "Site", Trait = "Trait", n = "Plots", R2_spacing = paste(R2c, "row spacing"), R2_leaf = paste(R2c, "leaf type"),
  R2_spacing_leaf = paste(R2c, "row spacing and leaf type"), R2_spacing_leaf_LOO = paste(R2c, "row spacing and leaf type, leave-one-out"),
  mean_38cm = "Mean, 38-cm rows", mean_76cm = "Mean, 76-cm rows", mean_broad = "Mean, broad leaflets", mean_narrow = "Mean, narrow leaflets", Unit = "Unit"))
d <- tabs[[4]]$df; d$Type <- rc(d$type, c(Bands = "Band", Indices = "Vegetation index")); d$Plots <- rc(d$spacing, c("Both spacings" = "All plots", "76-cm rows" = "76-cm rows", "38-cm rows" = "38-cm rows"))
clean$agreement <- pick("agreement", d, c(site = "Site", uav_dap = "UAV acquisition, days after planting", sat_dap = "Satellite acquisition, days after planting",
  Type = "Type", variable = "Band or index", Plots = "Plots", n = "Number of plots", r2 = R2c))
d <- tabs[[5]]$df; d$Site <- site_of(d$dataset); d$Platform <- plat_of(d$dataset)
clean$profiles <- pick("profiles", d, c(Site = "Site", Platform = "Sensor", variable = "Band or index", DAP = "Days after planting", n_plots = "Number of plots", median = "Median of the plot means"))
d <- tabs[[6]]$df; d$Site <- site_of(d$dataset); d$Platform <- plat_of(d$dataset); d$Trait <- rc(d$target, TRAIT); d$Algorithm <- rc(d$model, ALG)
d$Stage <- rc(d$stage, STAGE_NAME)
clean$single <- pick("single", d, c(Site = "Site", Platform = "Sensor", Trait = "Trait", TP = "Acquisition", date = "Date", DAP = "Days after planting", Stage = "Growth stage",
  Algorithm = "Algorithm", R2_mean = paste0("Test ", R2c, ", mean"), R2_sd = paste0("Test ", R2c, ", SD"), R2_p025 = paste0("Test ", R2c, ", 2.5th percentile"),
  R2_p975 = paste0("Test ", R2c, ", 97.5th percentile"), n_reps = "Repetitions"))
d <- tabs[[7]]$df; d$Features <- rc(d$run, FEAT); d$Site <- site_of(d$dataset); d$Platform <- plat_of(d$dataset); d$Trait <- rc(d$target, TRAIT); d$Best <- rc(d$best_fixed_model, ALG)
clean$allseason <- pick("allseason", d, c(Features = "Features", Site = "Site", Platform = "Platform", Trait = "Trait", n_reps = "Repetitions",
  R2_lasso = paste0("Test ", R2c, ", LASSO"), R2_ridge = paste0("Test ", R2c, ", Ridge"), R2_rf = paste0("Test ", R2c, ", RF"), R2_svm = paste0("Test ", R2c, ", SVM"),
  R2_stack = paste0("Test ", R2c, ", Stack"), Best = "Best base learner", R2_best_fixed = paste0("Test ", R2c, ", best base learner"),
  diff_stack_minus_best_fixed = "Stack minus best base learner", ci_lo = CI[["ci_lo"]], ci_hi = CI[["ci_hi"]],
  win_rate_vs_best_fixed = "Share of repetitions with the stack higher", p_paired_t = "P"))
d <- tabs[[8]]$df; d$Features <- rc(d$run, FEAT); d$Site <- rc(d$location, SITE); d$Trait <- rc(d$target, TRAIT); d$Algorithm <- rc(d$model, ALG)
clean$uavsat <- pick("uavsat", d, c(Features = "Features", Site = "Site", Trait = "Trait", Algorithm = "Algorithm", n_reps = "Repetitions",
  R2_uav = paste0("Test ", R2c, ", UAV"), R2_satellite = paste0("Test ", R2c, ", satellite"), diff_uav_minus_sat = "UAV minus satellite", ci_lo = CI[["ci_lo"]], ci_hi = CI[["ci_hi"]],
  uav_win_rate = "Share of repetitions with the UAV higher", sat_pct_of_uav = "Satellite as % of UAV"))
d <- tabs[[9]]$df; d$Features <- rc(d$run, FEAT); d$Site <- site_of(d$dataset); d$Platform <- plat_of(d$dataset); d$Trait <- rc(d$target, TRAIT)
clean$yardstick <- pick("yardstick", d, c(Features = "Features", Site = "Site", Platform = "Platform", Trait = "Trait", n_reps = "Repetitions",
  n_fit_median = "Training plots, median", n_test_median = "Test plots, median",
  R2_cov_test = paste0("Test ", R2c, ", row spacing and leaf type, mean"), R2_cov_test_sd = paste0("Test ", R2c, ", row spacing and leaf type, SD"),
  R2_stack_test = paste0("Test ", R2c, ", Stack"), diff_stack_minus_cov = "Stack minus row spacing and leaf type", ci_lo = CI[["ci_lo"]], ci_hi = CI[["ci_hi"]],
  win_rate = "Share of repetitions with the stack higher"))
d <- tabs[[10]]$df; d$Features <- rc(d$run, FEAT); d$Site <- site_of(d$dataset); d$Platform <- plat_of(d$dataset); d$Trait <- rc(d$target, TRAIT); d$Learner <- rc(d$algorithm, ALG)
clean$stackgain <- pick("stackgain", d, c(Features = "Features", Site = "Site", Platform = "Platform", Trait = "Trait", Learner = "Base learner",
  R2_algorithm = paste0("Test ", R2c, ", base learner"), R2_stack = paste0("Test ", R2c, ", Stack"), diff = "Stack minus base learner", ci_lo = CI[["ci_lo"]], ci_hi = CI[["ci_hi"]],
  win_rate = "Share of repetitions with the stack higher", p_paired_t = "P"))
d <- tabs[[11]]$df; d$Site <- rc(d$location, SITE); d$Platform <- rc(d$platform, PLAT); d$Trait <- rc(d$target, TRAIT); d$Unit <- rc(d$unit, UNIT)
d$Line <- ifelse(d$line == "LD11", "LD11-2170 (check)", d$line)
clean$plots <- pick("plots", d, c(Site = "Site", Platform = "Platform", Trait = "Trait", Plot_ID = "Plot", Line = "Line", spacing_cm = "Row spacing (cm)", leaf_type = "Leaf type",
  observed = "Observed", predicted = "Predicted", n_reps_in_test = "Repetitions as a test plot", Unit = "Unit"))
d <- tabs[[12]]$df; d$Site <- rc(d$location, SITE); d$Trait <- rc(d$target, TRAIT); d$Unit <- rc(d$unit, UNIT)
clean$`repeat` <- pick("repeat", d, c(Site = "Site", Trait = "Trait", n_plots = "Plots", n_genotypes = "Lines", n_genotypes_ge2 = "Lines with two or more plots",
  n_plots_in_ge2 = "Plots of those lines", mean = "Mean", sd = "SD", cv_pct = "CV (%)", mean_38cm = "Mean, 38-cm rows", mean_76cm = "Mean, 76-cm rows",
  icc_raw = "ICC", icc_spacing_adj = "ICC, row-spacing means removed", icc_adj_ci_lo = "ICC, row-spacing means removed, 95% CI lower",
  icc_adj_ci_hi = "ICC, row-spacing means removed, 95% CI upper", icc_spacing_adj_no_check = "ICC, row-spacing means removed, check excluded",
  icc_reml_spacing_fixed = "ICC, REML with row spacing as a fixed effect", var_genotype = "Among-line variance", var_residual = "Residual variance", Unit = "Unit"))
d <- tabs[[13]]$df; stopifnot(all(d$run == "growth_stage_means")); d$Site <- site_of(d$dataset); d$Platform <- plat_of(d$dataset); d$Trait <- rc(d$target, TRAIT); d$Algorithm <- rc(d$model, ALG)
clean$within <- pick("within", d, c(Site = "Site", Platform = "Platform", Trait = "Trait", Algorithm = "Algorithm", spacing_cm = "Row spacing (cm)", n = "Plots",
  R2_within = R2c, cor2_within = r2c, rho_within = RHO))
d <- tabs[[14]]$df; d$Site <- site_of(d$dataset); d$Platform <- plat_of(d$dataset); d$Trait <- rc(d$target, TRAIT); d$Algorithm <- rc(d$model, ALG); d$Unit <- rc(d$rmse_mae_unit, UNIT)
d$share <- 100 * d$fraction
clean$learning <- pick("learning", d, c(Site = "Site", Platform = "Sensor", Trait = "Trait", Algorithm = "Algorithm", share = "Training plots used (% of the training set)",
  n_train_median = "Training plots, median", n_reps = "Repetitions", r2_median = paste0("Test ", R2c, ", median"), r2_mean = paste0("Test ", R2c, ", mean"),
  r2_q25 = paste0("Test ", R2c, ", 25th percentile"), r2_q75 = paste0("Test ", R2c, ", 75th percentile"), r2_p025 = paste0("Test ", R2c, ", 2.5th percentile"),
  r2_p975 = paste0("Test ", R2c, ", 97.5th percentile"), rmse_median = "RMSE, median", mae_median = "MAE, median", Unit = "Unit"))
d <- tabs[[15]]$df; d$Site <- site_of(d$dataset); d$Platform <- plat_of(d$dataset); d$Trait <- rc(d$target, TRAIT); d$Algorithm <- rc(d$model, ALG)
d$Model <- rc(d$window, WIN); d$Baseline <- rc(d$baseline, WIN)
clean$window <- pick("window", d, c(Site = "Site", Platform = "Sensor", Trait = "Trait", Algorithm = "Algorithm", Model = "Model", Baseline = "Baseline",
  R2_window = paste0("Test ", R2c, ", model"), R2_baseline = paste0("Test ", R2c, ", baseline"), diff = "Model minus baseline", ci_lo = CI[["ci_lo"]], ci_hi = CI[["ci_hi"]],
  win_rate = "Share of repetitions with the model higher", p_paired_t = "P"))
d <- tabs[[16]]$df; d$Direction <- rc(d$direction, DIR); d$Platform <- rc(d$platform, PLAT); d$Trait <- rc(d$target, TRAIT); d$Algorithm <- rc(d$model, ALG)
d$Within <- rc(d$best_fixed_model, ALG); d$Unit <- rc(d$bias_rmse_unit, UNIT)
clean$transfer <- pick("transfer", d, c(Direction = "Direction", Platform = "Platform", Trait = "Trait", Algorithm = "Algorithm", n_target = "Receiving-site plots",
  R2_ss = paste("Predictive", R2c), cor2 = r2c, rho = RHO, bias = "Bias", slope_obs_on_pred = "Slope of observed on predicted", rmse = "RMSE",
  R2_recal_intercept = paste0(R2c, ", intercept recalibrated"), R2_recal_slope = paste0(R2c, ", intercept and slope recalibrated"),
  k_cal = "Recalibration plots, median", k_cal_min = "Recalibration plots, minimum", k_cal_max = "Recalibration plots, maximum",
  R2_pooled_10pct = paste0(R2c, ", pooled with 10% of receiving-site plots"), cor2_pooled_10pct = paste0(r2c, ", pooled with 10% of receiving-site plots"),
  R2_target_only_10pct = paste0(R2c, ", 10% of receiving-site plots alone"), R2_within_location = paste0(R2c, ", within-site model"), Within = "Within-site model",
  pct_within_direct = "Direct, % of within-site", pct_within_recal_i = "Intercept recalibrated, % of within-site",
  pct_within_recal_s = "Intercept and slope recalibrated, % of within-site", pct_within_pooled = "Pooled 10%, % of within-site",
  n_reps_with_undefined_metric = "Repetitions with an undefined correlation", Unit = "Unit of bias and RMSE"))
d <- tabs[[17]]$df; d$Direction <- rc(d$direction, DIR); d$Platform <- rc(d$platform, PLAT); d$Trait <- rc(d$target, TRAIT); d$Algorithm <- rc(d$model, ALG)
d$share <- 100 * d$proportion
clean$pooling <- pick("pooling", d, c(Direction = "Direction", Platform = "Platform", Trait = "Trait", Algorithm = "Algorithm", share = "Receiving-site plots used (%)",
  n_local_plots = "Receiving-site plots used", n_reps = "Repetitions", R2_pooled = paste0(R2c, ", source site and receiving-site plots"),
  R2_local_only = paste0(R2c, ", receiving-site plots alone"), pooled_minus_local = "Pooled minus alone", n_reps_pooled_better = "Repetitions with pooling higher",
  diff_p025 = "Pooled minus alone, 2.5th percentile", diff_p975 = "Pooled minus alone, 97.5th percentile", R2_within_location = paste0(R2c, ", within-site model"),
  pct_within_pooled = "Pooled, % of within-site", pct_within_local = "Alone, % of within-site"))
stopifnot(identical(names(clean), vapply(tabs, `[[`, "", "key")))
for (k in names(clean)[-1]) stopifnot(nrow(clean[[k]]) == nrow(tabs[[which(names(clean) == k)]]$df))

TITLE <- c(
  accounting = "Plots and lines at each site, from the field trial to the modeled data sets.",
  dates = "Date, days after planting and growth stage of each UAV flight and satellite acquisition.",
  design = "Variation in peak leaf area index and yield explained by row spacing and leaf type alone.",
  agreement = "Agreement between UAV and satellite plot means for each band and vegetation index.",
  profiles = "Seasonal course of the bands and vegetation indices at each site.",
  single = "Accuracy of single-date models for each algorithm and acquisition date.",
  allseason = "Accuracy of all-season models for each site and platform.",
  uavsat = "Difference in accuracy between UAV and satellite models.",
  yardstick = "Accuracy of row spacing and leaf type alone on the test plots of the imagery models.",
  stackgain = "Gain in accuracy from stacking over each base learner.",
  plots = "Observed and predicted peak leaf area index and yield for each plot.",
  `repeat` = "Repeatability of peak leaf area index and yield among plots of the same line.",
  within = "Accuracy within each row spacing.",
  learning = "Accuracy of ridge regression with increasing numbers of training plots.",
  window = "Accuracy with imagery from one growth-stage window, and with two feature constructions.",
  transfer = "Transfer of models between the two sites, with recalibration and pooled retraining.",
  pooling = "Accuracy at the receiving site with increasing numbers of receiving-site training plots.")
NOTE <- c(
  accounting = "Counts per site. Modeled plots are near-isogenic line and primary check plots with the trait value.",
  dates = "Days after planting from the planting dates, 4 June 2024 at SoyFACE and 30 May 2024 at the Energy Farm. Growth stages: vegetative before 45.5, reproductive from 45.5 to 80.5 and maturation after 80.5 days after planting.",
  design = "Linear models fitted to all modeled plots of a site. Leave-one-out R² is from the prediction residual sum of squares.",
  agreement = "R², squared Pearson correlation between the UAV and satellite means of the same plots, for each pair of acquisitions taken within 2 days of each other, over all plots and within each row spacing.",
  profiles = "Median over the modeled plots of the plot means on each acquisition date. Band values are in the units of each sensor's product and are not comparable between sensors.",
  single = "Models trained on the imagery of one acquisition date. Test R² over 50 repetitions. Percentiles describe the spread over repetitions.",
  allseason = "Means over 50 repetitions. Growth-stage means: 336 features. Whole-season statistics: 560 features. Differences are paired by repetition.",
  uavsat = "Paired over the 50 test sets that the UAV and satellite models of a site share. Combined-platform models used their own splits and are not included.",
  yardstick = "A linear model of row spacing and leaf type, refitted in each repetition on the plots outside the test set and scored on the same test plots as the stack.",
  stackgain = "Differences paired by repetition over 50 repetitions.",
  plots = "Out-of-sample predictions of the stack trained on growth-stage means, averaged over the repetitions in which the plot was in the test set.",
  `repeat` = "Intraclass correlation (ICC) from a one-way random-effects analysis of variance among lines with two or more plots. CI from 1,000 bootstrap resamples of lines. Variances in the unit squared.",
  within = "R² within one row spacing from the out-of-sample predictions averaged per plot (growth-stage means).",
  learning = "Ridge regression on whole-season statistics (560 features), trained on a share of each repetition's training plots and scored on its test plots.",
  window = "Window models: five temporal statistics (mean, maximum, minimum, SD and coefficient of variation) of the acquisitions within one growth stage. All dates: the same statistics over all acquisitions (560 features). Growth-stage means: 336 features. Paired over the same 50 splits.",
  transfer = "Models trained at one site and applied to all plots of the other. Means over 50 repetitions. Recalibration was fitted on randomly drawn receiving-site plots, as many as the 10% pooling used. Within-site model: the best base learner trained and tested at the receiving site.",
  pooling = "Models retrained on the source site plus a share of the receiving-site plots, or on the same receiving-site plots alone, scored on the remaining receiving-site plots. Percentiles of the paired difference over 50 repetitions.")
stopifnot(identical(sort(names(TITLE)), sort(names(clean))), identical(sort(names(NOTE)), sort(names(clean))))
stopifnot(!any(grepl("[Mm]aturity", c(TITLE, NOTE, unlist(lapply(clean, function(x) unlist(lapply(x[vapply(x, is.character, TRUE)], unique))))))))   # the third window is called "maturation"

## ==== 3. write ====================================================================================================================
B <- createStyle(textDecoration = "bold"); IT <- createStyle(textDecoration = "italic", fontColour = "#404040")
H <- createStyle(textDecoration = "bold", border = "bottom", wrapText = TRUE, valign = "top")
wb <- createWorkbook(creator = ""); addWorksheet(wb, "Contents")
cont <- c("Supplementary data",
  "Satellite imagery at submeter resolution approaches UAV accuracy for canopy and yield phenotyping in soybean field plots", "",
  "Contents", vapply(tabs, function(t) paste0(t$id, ". ", TITLE[[t$key]]), ""), "",
  "Abbreviations and definitions",
  "SoyFACE and Energy Farm, the two field sites in Champaign County, Illinois. UAV, uncrewed aerial vehicle (DJI Mavic 3 Multispectral). Satellite, Pléiades Neo. Combined, UAV and satellite features together.",
  "LAI, leaf area index. LASSO, least absolute shrinkage and selection operator. RF, random forest. SVM, support vector machine. PLS, partial least squares. XGBoost, extreme gradient boosting. Stack, ridge regression on the out-of-fold predictions of LASSO, Ridge, RF and SVM.",
  "Repetitions, 50 random splits of the plots into training (70%), validation (15%) and test (15%) sets, with all plots of a line in the same set.",
  "Test R², 1 minus the residual sum of squares over the total sum of squares on the test plots (negative when worse than the mean). r², squared Pearson correlation. ρ, Spearman correlation. RMSE, root-mean-square error. MAE, mean absolute error. SD, standard deviation. CV, coefficient of variation.",
  "CI, 95% confidence interval of a difference paired by repetition, from the corrected resampled t statistic (Nadeau and Bengio, 2003), which allows for the overlap between training sets. P, the matching two-sided P value. Percentiles describe the spread over repetitions and are not confidence intervals.",
  "Units: peak LAI in m² m⁻². Yield in kg ha⁻¹ at 13% moisture. Row spacing in cm.")
writeData(wb, "Contents", data.frame(x = cont), colNames = FALSE); setColWidths(wb, "Contents", 1, 150)
addStyle(wb, "Contents", B, rows = c(1, 4, 6 + length(tabs)), cols = 1, gridExpand = TRUE); addStyle(wb, "Contents", IT, rows = 2, cols = 1)
for (t in tabs) {
  sh <- t$id; addWorksheet(wb, sh); df <- clean[[t$key]]
  writeData(wb, sh, paste0(t$id, ". ", TITLE[[t$key]]), startRow = 1, colNames = FALSE); addStyle(wb, sh, B, rows = 1, cols = 1)
  writeData(wb, sh, NOTE[[t$key]], startRow = 2, colNames = FALSE); addStyle(wb, sh, IT, rows = 2, cols = 1)
  writeData(wb, sh, df, startRow = 4, colNames = TRUE, headerStyle = H)
  setColWidths(wb, sh, cols = seq_len(ncol(df)), widths = pmin(pmax(nchar(names(df)) * 0.75, 10), 26)); setRowHeights(wb, sh, 4, 45)
  if (t$key == "accounting") setColWidths(wb, sh, 1, 48)
  freezePane(wb, sh, firstActiveRow = 5)
  cat(sprintf("  %-10s %5d rows x %2d cols  %s\n", t$id, nrow(df), ncol(df), TITLE[[t$key]]))
}
out <- file.path(ROOT, "results", "prediction", "supplementary", "Supplementary_Data.xlsx"); dir.create(dirname(out), recursive = TRUE, showWarnings = FALSE); saveWorkbook(wb, out, overwrite = TRUE); cat("Wrote", out, "\n")
cat("Supplementary data workbook done.\n")
