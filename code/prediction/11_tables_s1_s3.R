###############################################################################
# 11_tables_s1_s3.R -- Tables S1 (imagery) and S3 (hyperparameter search spaces)
#   S1  per site and sensor: number of acquisition dates and their days after planting, altitude, bands, pixel size,
#       median pixels per 76- and 38-cm plot and the share of outlier pixels removed. Counts from 04_single_date_accuracy.R and
#       02_descriptive.R, pixel sizes from 03_pixel_size.R (outline area / pixel count, checked against the raster
#       resolution); sensor facts as in the Methods (band limits as stated by the image provider; flight heights;
#       orbit altitude).
#   S3  the tuning grids of the pipeline, read from code/imagery_pipeline/config/config.R (models, meta_modeling) and
#       R/utils_models.R (how mtry and the PLS components are built); the stack's lambda from
#       05_growth_stage_means/05_shared_functions.R. Every grid below is checked against config.R when the script runs.
# Output: figures/prediction/Supplementary/TableS1/ and TableS3/: the table as CSV and its notes as text (both read by
#         14_supplementary_tables_docx.py, which writes the Word version)
###############################################################################
.code_dir <- local({ a <- commandArgs(); f <- c(sub("^--file=", "", a[grepl("^--file=", a)]), a[which(a %in% c("-f", "--file")) + 1]); f <- f[!is.na(f) & nzchar(f) & file.exists(f)]
  if (length(f)) dirname(normalizePath(f[1])) else if (file.exists("code/prediction/00_setup.R")) normalizePath(file.path("code", "prediction")) else normalizePath(".") })
source(file.path(.code_dir, "00_setup.R"))

## ---- Table S1: imagery --------------------------------------------------------------------------------------------------------
D1 <- fig_dir(file.path("Supplementary", "TableS1"))
Q <- read.csv(file.path(res_dir("descriptive"), "imagery_pixels_qc.csv"), stringsAsFactors = FALSE)
A <- read.csv(file.path(res_dir("single_date_accuracy"), "acquisition_dates_dap.csv"), stringsAsFactors = FALSE)
G <- read.csv(file.path(res_dir("pixel_size"), "gsd_by_date.csv"), stringsAsFactors = FALSE)
KEY <- c(SF_SATELLITE = "SoyFACE", EF_SATELLITE = "Energy Farm", SF_UAV = "SoyFACE", EF_UAV = "Energy Farm")       # column order
q <- function(ds) Q[Q$location == sub("_.*", "", ds) & Q$platform == sub(".*_", "", ds), ]
stopifnot(all(vapply(names(KEY), function(ds) nrow(q(ds)) == 1, TRUE)), all(names(KEY) %in% A$dataset))
dates <- vapply(names(KEY), function(ds) sum(A$dataset == ds), 1L)
stopifnot(all(dates == vapply(names(KEY), function(ds) q(ds)$n_acquisitions, 1)))                 # 04_single_date_accuracy.R and 02_descriptive.R agree
dap <- vapply(names(KEY), function(ds) { d <- A$DAP[A$dataset == ds]; sprintf("%d–%d", min(d), max(d)) }, "")
big <- function(x) formatC(round(x), format = "d", big.mark = ",")
px76 <- vapply(names(KEY), function(ds) big(q(ds)$px_76cm_plot), ""); px38 <- vapply(names(KEY), function(ds) big(q(ds)$px_38cm_plot), "")
qc <- vapply(names(KEY), function(ds) { r <- q(ds); sprintf("%.2f (%.2f–%.2f)", r$pct_pixels_removed, r$pct_removed_per_acquisition_min, r$pct_removed_per_acquisition_max) }, "")
gu <- function(loc) G$gsd_cm_median[G$platform == "UAV" & G$location == loc]
stopifnot(length(gu("SF")) == 26, length(gu("EF")) == 11, sum(gu("SF") < 0.7) == 1, all(gu("EF") < 0.7))
low <- G$date[G$platform == "UAV" & G$location == "SF" & G$gsd_cm_median < 0.7]
stopifnot(low == "2024-08-09")                                                                     # the 9 August flight (Methods)
CC <- read.csv(file.path(res_dir("pixel_size"), "crop_raster_resolution.csv"), stringsAsFactors = FALSE)
stopifnot(nrow(CC) == 8, all(abs(CC$ratio - 1) < 0.03))                                         # estimates = raster resolution (03_pixel_size.R)
gsd_uav <- c(SF = sprintf("%.2f cm (one flight %.2f cm)", median(gu("SF")), min(gu("SF"))), EF = sprintf("%.2f cm", median(gu("EF"))))
gsat <- G$gsd_cm_median[G$platform == "Satellite"] / 100; stopifnot(length(gsat) == 12, all(gsat > 0.2 & gsat < 0.3))
gsd_sat <- sprintf("1.2 m multispectral, pansharpened to 0.3 m (delivered %.2f–%.2f m)", min(gsat), max(gsat))
CSAT <- CC[CC$platform == "Satellite", ]; mo <- substr(CSAT$date, 6, 7); stopifnot(setequal(mo, c("07", "08")))
grid_txt <- function(m) { z <- CSAT[mo == m, ]; stopifnot(diff(range(z$crop_ew_cm)) < 0.5, diff(range(z$crop_ns_cm)) < 0.5)
  sprintf("%.2f × %.2f m", mean(z$crop_ew_cm) / 100, mean(z$crop_ns_cm) / 100) }
sat_by_month <- tapply(G$gsd_cm_median[G$platform == "Satellite"], substr(G$date[G$platform == "Satellite"], 6, 7), range)
stopifnot(diff(sat_by_month[["07"]]) < 0.5, all(vapply(sat_by_month[c("08", "09")], function(r) diff(r) < 0.5, TRUE)),
          abs(mean(sat_by_month[["08"]]) - mean(sat_by_month[["09"]])) < 0.5)                    # July dates alike, August-September alike
T1 <- data.frame(stringsAsFactors = FALSE, check.names = FALSE,
  Item = c("Number of acquisition dates", "Days after planting (range)", "Altitude",   # a count; then the first and the last day
           "Bands used (nm)", "Pixel size",
           "Pixels per 76-cm plot (median)", "Pixels per 38-cm plot (median)", "Outlier pixels removed (%)"),
  `Satellite, SoyFACE` = c(dates[1], dap[1], "620 km (orbit)", "Green 530–590, red 620–690, red edge 700–750, NIR 770–880",
                           gsd_sat, px76[1], px38[1], qc[1]),
  `Satellite, Energy Farm` = c(dates[2], dap[2], "620 km (orbit)", "as SoyFACE", "as SoyFACE", px76[2], px38[2], qc[2]),
  `UAV, SoyFACE` = c(dates[3], dap[3], "27 m above ground", "Green 560 ± 16, red 650 ± 16, red edge 730 ± 16, NIR 860 ± 26",
                     gsd_uav[["SF"]], px76[3], px38[3], qc[3]),
  `UAV, Energy Farm` = c(dates[4], dap[4], "12 m above ground", "as SoyFACE", gsd_uav[["EF"]], px76[4], px38[4], qc[4]))
write.csv(T1, file.path(D1, "TableS1_imagery.csv"), row.names = FALSE, fileEncoding = "UTF-8")
NOTES1 <- c(
  "Pixels per plot are the pixels inside the plot outline before outlier removal, as the median over the modeled plots of each spacing on each acquisition date, then the median over dates.",
  "Outlier pixels had |z| > 3 in any band within their plot and were removed from all bands. The share removed is over all modeled plots (317 at SoyFACE, 233 at the Energy Farm) and dates, with the range over dates in parentheses.",
  "Satellite bands as stated by the image provider. UAV bands as center ± half bandwidth.",
  sprintf("Pixel size is the side of a square pixel of the same ground area, the median over acquisitions of the plot outline area divided by the number of pixels inside it. It matched the raster resolution of the images on one July and one August date of each sensor and site. The satellite images were delivered on a grid of %s cells in July and %s cells in August and September. The SoyFACE UAV flight of 9 August had a pixel size of %.2f cm.", grid_txt("07"), grid_txt("08"), min(gu("SF"))),
  "NIR, near-infrared.")
writeLines(NOTES1, file.path(D1, "TableS1_notes.txt"), useBytes = TRUE)   # read by 14_supplementary_tables_docx.py

## ---- Table S3: hyperparameter search spaces -----------------------------------------------------------------------------------
D3 <- fig_dir(file.path("Supplementary", "TableS3"))
CFG <- readLines(file.path(IN_CODE, "config", "config.R"), warn = FALSE)
has <- function(pattern) any(grepl(pattern, CFG, fixed = TRUE))
stopifnot(has("lambda_seq = 10^seq(-4, 1, length.out = 100)"), has("lambda_seq = 10^seq(-4, 2, length.out = 100)"),
          has("n_features_by  = 5L"), has("n_features_min = 5L"), has("n_features_max = 50L"), has("vif_threshold  = 10"),
          has("max_ncomp = 20L"), has("mtry_multipliers = c(0.5, 1, 1.5, 2)"), has("ntree_seq        = 500L"), has("nodesize_seq     = c(5L, 10L, 15L)"),
          has("max_depth_seq        = c(3L, 4L, 5L, 6L, 8L)"), has("eta_seq              = c(0.01, 0.05, 0.1, 0.2)"),
          has("subsample_seq        = c(0.6, 0.8, 1.0)"), has("colsample_bytree_seq = c(0.6, 0.8, 1.0)"), has("nrounds_max          = 500L"),
          has("early_stop           = 20L"), has("C_seq     = 10^seq(-2, 3, length.out = 7)"), has("gamma_seq = 10^seq(-4, 0, length.out = 6)"),
          has("n_folds_oof   = 5L"), has("meta_learners = c(\"ridge\")"), has("cv_folds = NULL"))
BOTH <- "Single dates and all-season models"; SINGLE <- "Single dates only"
S3 <- data.frame(stringsAsFactors = FALSE,
  Algorithm = c("LASSO", "Ridge regression", rep("Random forest", 3), rep("Support vector machine (radial kernel)", 2),
                rep("Stepwise linear regression", 2), "Partial least squares", rep("XGBoost", 5), "Stack (ridge meta-learner)"),
  Used_for = c(BOTH, BOTH, rep(BOTH, 3), rep(BOTH, 2), rep(SINGLE, 2), SINGLE, rep(SINGLE, 5), "All-season models"),
  Hyperparameter = c("λ (penalty)", "λ (penalty)", "Variables tried at each split (mtry)", "Number of trees", "Minimum node size",
                     "Cost (C)", "Kernel width (γ)", "Number of features", "Variance inflation factor limit", "Number of components",
                     "Maximum tree depth", "Learning rate (eta)", "Row subsample", "Column subsample per tree", "Boosting rounds", "λ (penalty)"),
  Values = c("100 values, log-spaced from 10⁻⁴ to 10¹", "100 values, log-spaced from 10⁻⁴ to 10²",
             "p/3 (rounded down) × 0.5, 1, 1.5 and 2, rounded, from 1 to p", "500 (fixed)", "5, 10, 15",
             "7 values, log-spaced from 10⁻² to 10³", "6 values, log-spaced from 10⁻⁴ to 10⁰",
             "5 to min(50, p), in steps of 5", "10 (fixed)", "1 to min(20, p, n − 1)",
             "3, 4, 5, 6, 8", "0.01, 0.05, 0.1, 0.2", "0.6, 0.8, 1.0", "0.6, 0.8, 1.0", "Up to 500, stopped after 20 rounds without improvement",
             "Chosen by 5-fold cross-validation on the base learners' out-of-fold predictions (lowest mean squared error)"))
names(S3)[2] <- "Used for"; names(S3)[4] <- "Values searched"
write.csv(S3, file.path(D3, "TableS3_hyperparameters.csv"), row.names = FALSE, fileEncoding = "UTF-8")
NOTES3 <- c(
  "p, number of features. n, number of training plots. In each repetition, hyperparameters were chosen by the root-mean-square error on the validation set (15% of the plots). The base learners' out-of-fold predictions for the stack came from 5-fold cross-validation within the training set.",
  "LASSO, least absolute shrinkage and selection operator. XGBoost, extreme gradient boosting.")
writeLines(NOTES3, file.path(D3, "TableS3_notes.txt"), useBytes = TRUE)   # read by 14_supplementary_tables_docx.py
cat("Tables S1 and S3 done.\n")
