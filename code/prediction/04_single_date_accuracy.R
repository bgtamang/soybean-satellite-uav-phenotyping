###############################################################################
# 04_single_date_accuracy.R -- single-date (per acquisition) prediction of peak LAI and yield
#
# PURPOSE  The single-date accuracy table behind Figure 3A-B, from the single-date single-flight outputs, with the
#          acquisition date and days after planting from the harmonized tables. Also tabulates the sampling-date run, which
#          predicts the LAI measured on each sampling date (concurrent LAI).
#
# INPUTS (read only)
#   outputs/single_date/<DATASET>_TP<nn>_<target>_model_metrics_summary.csv  (49 dates x 2 targets x 7 algorithms)
#   data/processed/<DATASET>_harmonized.csv   (Date column -> DAP, ordered dates -> TP index)
#   outputs/sampling_date/individual_timepoints/ and xgboost/ *_model_metrics_summary.csv  (concurrent LAI)
# OUTPUTS  results/prediction/single_date_accuracy/  acquisition_dates_dap.csv, single_date_r2.csv (long), single_date_best_per_date.csv,
#          concurrent_lai_r2.csv
###############################################################################
.code_dir <- local({
  a <- commandArgs(); f <- c(sub("^--file=", "", a[grepl("^--file=", a)]), a[which(a %in% c("-f", "--file")) + 1])
  f <- f[!is.na(f) & nzchar(f) & file.exists(f)]
  if (length(f)) dirname(normalizePath(f[1])) else if (file.exists("code/prediction/00_setup.R")) normalizePath(file.path("code", "prediction")) else normalizePath(".")
})
source(file.path(.code_dir, "00_setup.R"))
OUT <- res_dir("single_date_accuracy")
PLANT <- c(SF = as.Date("2024-06-04"), EF = as.Date("2024-05-30"))
stage_of <- function(dap) ifelse(dap <= 45, "Vegetative", ifelse(dap <= 80, "Reproductive", "Maturity"))   # the boundaries the models used

## ---- date -> DAP -> TP index per dataset (from harmonized Date column) -----------------------------------
dap_map <- do.call(rbind, lapply(c("SF_UAV", "SF_SATELLITE", "EF_UAV", "EF_SATELLITE"), function(ds) {
  h <- read.csv(file.path(IN_DATA, "processed", paste0(ds, "_harmonized.csv")), stringsAsFactors = FALSE)
  loc <- sub("_.*", "", ds)
  d <- sort(unique(as.Date(sub("^(SF|EF)_", "", unique(h$Date)), format = "%m-%d-%y")))
  data.frame(dataset = ds, TP = seq_along(d), date = d, DAP = as.integer(d - PLANT[loc]), stringsAsFactors = FALSE)
}))
dap_map$stage <- stage_of(dap_map$DAP)
write.csv(dap_map, file.path(OUT, "acquisition_dates_dap.csv"), row.names = FALSE)

## ---- single-date: peak LAI and yield from each flight ----------------------------------------------------------
files <- list.files(file.path(IN_OUTPUTS, "single_date"), pattern = "_model_metrics_summary\\.csv$", recursive = TRUE, full.names = TRUE)
p11 <- do.call(rbind, lapply(files, function(f) { m <- read.csv(f, stringsAsFactors = FALSE); m[m$metric == "R2", ] }))
p11$dataset_base <- sub("_TP\\d+$", "", p11$dataset); p11$TP <- as.integer(sub(".*_TP(\\d+)$", "\\1", p11$dataset))
p11 <- merge(p11, dap_map, by.x = c("dataset_base", "TP"), by.y = c("dataset", "TP"), all.x = TRUE)
stopifnot(!any(is.na(p11$DAP)))
## the pipeline's ci_lower / ci_upper are the 2.5th / 97.5th percentiles of the 50 repetition values (02_shared_functions.R),
## i.e. the spread across repetitions, not a confidence interval of the mean: written as R2_p025 / R2_p975
long <- data.frame(dataset = p11$dataset_base, target = p11$target, TP = p11$TP, date = p11$date, DAP = p11$DAP, stage = p11$stage,
                   model = p11$model, R2_mean = p11$mean, R2_sd = p11$sd, R2_p025 = p11$ci_lower, R2_p975 = p11$ci_upper, n_reps = p11$n_reps,
                   stringsAsFactors = FALSE)
long <- long[order(long$target, long$dataset, long$DAP, long$model), ]; rownames(long) <- NULL
write.csv(long, file.path(OUT, "single_date_r2.csv"), row.names = FALSE)

best <- do.call(rbind, lapply(split(long, list(long$dataset, long$target, long$DAP), drop = TRUE), function(s) {
  b <- s[which.max(s$R2_mean), ]
  data.frame(dataset = b$dataset, target = b$target, TP = b$TP, date = b$date, DAP = b$DAP, stage = b$stage,
             best_model = b$model, best_R2 = b$R2_mean, median_R2 = median(s$R2_mean), min_R2 = min(s$R2_mean), max_R2 = max(s$R2_mean),
             n_models = nrow(s), stringsAsFactors = FALSE) }))
best <- best[order(best$target, best$dataset, best$DAP), ]; rownames(best) <- NULL
write.csv(best, file.path(OUT, "single_date_best_per_date.csv"), row.names = FALSE)

## ---- sampling-date individual timepoints: LAI measured on the date -------------------------
f1 <- c(list.files(file.path(IN_OUTPUTS, "sampling_date", "individual_timepoints"), pattern = "_model_metrics_summary\\.csv$", full.names = TRUE),
        list.files(file.path(IN_OUTPUTS, "sampling_date", "xgboost"),         pattern = "_model_metrics_summary\\.csv$", full.names = TRUE))
c1 <- do.call(rbind, lapply(f1, function(f) { m <- read.csv(f, stringsAsFactors = FALSE); m[m$metric == "R2", ] }))
c1$dataset_base <- sub("_(LAI|yield)_TP\\d+$", "", c1$dataset); c1$LAI_TP <- as.integer(sub(".*_TP(\\d+)$", "\\1", c1$target))
c1 <- unique(c1[, c("dataset_base", "LAI_TP", "target", "model", "mean", "sd", "ci_lower", "ci_upper", "n_reps")])
names(c1) <- c("dataset", "LAI_TP", "target", "model", "R2_mean", "R2_sd", "R2_p025", "R2_p975", "n_reps")   # percentiles, as above
write.csv(c1[order(c1$dataset, c1$LAI_TP, c1$model), ], file.path(OUT, "concurrent_lai_r2.csv"), row.names = FALSE)

cat("Single-date tables written.\n")
