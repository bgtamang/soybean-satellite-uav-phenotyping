#!/usr/bin/env Rscript
###############################################################################
#   Learning Curve Analysis — Ridge Regression
#
#   Trains ridge regression at 9 training-set fractions (0.25-1.0)
#   to assess whether model performance has plateaued at current sample size.
#
#   Takes DATASET and TARGET as command-line arguments (run_all.R sets them
#   as variables instead).
#   Usage:  Rscript run_learning_curve.R SF_UAV peak_lai
#           Rscript run_learning_curve.R EF_SATELLITE yield
#
#   Output: outputs/learning_curve/{DATASET}_{TARGET}_per_rep.csv and
#           outputs/learning_curve/{DATASET}_{TARGET}_summary.csv
###############################################################################

MODEL  <- "ridge"
N_REPS <- 50L

# ---- Parse command-line args (or use DATASET/TARGET set by run_all.R) -----
args <- commandArgs(trailingOnly = TRUE)
if (length(args) >= 2L) {
  DATASET <- args[1]
  TARGET  <- args[2]
} else if (!exists("DATASET") || !exists("TARGET")) {
  stop("Usage: Rscript run_learning_curve.R <DATASET> <TARGET>\n",
       "  e.g.: Rscript run_learning_curve.R SF_UAV peak_lai", call. = FALSE)
}

# ---- Setup -----------------------------------------------------------------
SCRIPT_DIR <- tryCatch({
  a <- commandArgs(trailingOnly = FALSE)
  file_arg <- grep("^--file=", a, value = TRUE)
  if (length(file_arg) > 0L)
    dirname(normalizePath(sub("^--file=", "", file_arg[1L]), winslash = "/"))
  else getwd()
}, error = function(e) getwd())

# Resolve project root by searching candidate paths
.find_project_root <- function() {
  candidates <- c(
    file.path(SCRIPT_DIR, "../.."),          # direct: ridge/run_learning_curve.R -> project
    getwd(),                                  # if run from project root
    file.path(getwd(), ".."),                 # if run from 08_learning_curve/
    file.path(getwd(), "../..")              # if run from 08_learning_curve/ridge/
  )
  for (p in candidates) {
    pp <- normalizePath(p, winslash = "/", mustWork = FALSE)
    if (file.exists(file.path(pp, "config", "config.R"))) return(pp)
  }
  stop("Cannot locate project root (expected config/config.R).", call. = FALSE)
}
PROJECT_ROOT <- .find_project_root()

source(file.path(PROJECT_ROOT, "config", "packages.R"))
source(file.path(PROJECT_ROOT, "config", "config.R"))
source(file.path(PROJECT_ROOT, "R", "utils_common.R"))
source_utilities(PROJECT_ROOT)
source(file.path(PROJECT_ROOT, "02_single_date_models",
                 "02_shared_functions.R"))
load_packages(verbose = FALSE, exclude_groups = "spatial")

cat(sprintf("\n=== Learning Curve: %s | %s | %s | %d reps ===\n\n",
            DATASET, TARGET, MODEL, N_REPS))

# ---- Load and aggregate data -----------------------------------------------
data_file <- file.path(CONFIG$paths$data_processed,
                        paste0(DATASET, "_harmonized.csv"))
data <- load_dataset(data_file, name = paste0(DATASET, " harmonized"))
validate_data_structure(data,
  required_cols = c("Plot_ID", "Spacing", "Leaf_type", TARGET),
  name = DATASET)

cat("Performing temporal aggregation...\n")
data_agg <- prepare_temporal_aggregation(data, TARGET, CONFIG, growth_stage = NULL)
cat(sprintf("Aggregated: %d plots x %d columns\n", nrow(data_agg), ncol(data_agg)))

# ---- Config ----------------------------------------------------------------
FRACTIONS <- CONFIG$learning_curve$train_fractions
PLATEAU_THRESH <- CONFIG$learning_curve$plateau_threshold

cat(sprintf("Training fractions: %s\n", paste(FRACTIONS, collapse = ", ")))
cat(sprintf("Plateau threshold: %.3f\n\n", PLATEAU_THRESH))

# ---- Run learning curve ----------------------------------------------------
results <- vector("list", N_REPS * length(FRACTIONS))
idx <- 0L
t0 <- proc.time()

for (rep in seq_len(N_REPS)) {
  seed <- get_rep_seed(rep, CONFIG)
  split <- create_plot_aware_split(data_agg, TARGET, CONFIG, seed = seed)

  feature_cols <- identify_feature_cols(data_agg, CONFIG)
  feature_cols <- intersect(feature_cols, colnames(data_agg))
  feature_cols <- feature_cols[vapply(data_agg[, feature_cols, drop = FALSE],
                                       is.numeric, logical(1))]

  X_full_train <- as.matrix(split$train[, feature_cols, drop = FALSE])
  y_full_train <- split$train[[TARGET]]
  X_val        <- as.matrix(split$val[, feature_cols, drop = FALSE])
  y_val        <- split$val[[TARGET]]
  X_test       <- as.matrix(split$test[, feature_cols, drop = FALSE])
  y_test       <- split$test[[TARGET]]

  n_train <- nrow(X_full_train)

  for (frac in FRACTIONS) {
    n_use <- max(3L, round(n_train * frac))

    if (frac < 1.0) {
      set.seed(seed + round(frac * 100))
      sub_idx <- sample.int(n_train, n_use)
      X_train_sub <- X_full_train[sub_idx, , drop = FALSE]
      y_train_sub <- y_full_train[sub_idx]
    } else {
      X_train_sub <- X_full_train
      y_train_sub <- y_full_train
    }

    pp <- preprocess_pipeline(X_train_sub, X_val, X_test, CONFIG,
                               needs_scaling = FALSE)

    fit <- tryCatch(
      train_ridge(pp$X_train, y_train_sub, pp$X_val, y_val, CONFIG),
      error = function(e) NULL
    )

    if (!is.null(fit)) {
      preds <- predict_model(fit, pp$X_test, MODEL)
      r2   <- 1 - sum((y_test - preds)^2) / sum((y_test - mean(y_test))^2)
      rmse <- sqrt(mean((y_test - preds)^2))
      mae  <- mean(abs(y_test - preds))
    } else {
      r2 <- NA_real_; rmse <- NA_real_; mae <- NA_real_
    }

    idx <- idx + 1L
    results[[idx]] <- data.frame(
      dataset  = DATASET,
      target   = TARGET,
      model    = MODEL,
      rep      = rep,
      fraction = frac,
      n_train  = n_use,
      n_test   = length(y_test),
      r2       = r2,
      rmse     = rmse,
      mae      = mae,
      stringsAsFactors = FALSE
    )
  }

  if (rep %% 10 == 0) {
    elapsed <- (proc.time() - t0)["elapsed"]
    cat(sprintf("  Rep %d/%d  (%.1f sec elapsed)\n", rep, N_REPS, elapsed))
  }
}

elapsed_total <- (proc.time() - t0)["elapsed"]
cat(sprintf("\nCompleted %d reps in %.1f seconds\n", N_REPS, elapsed_total))

# ---- Combine and summarize -------------------------------------------------
per_rep <- do.call(rbind, results)

summary_df <- do.call(rbind, lapply(
  split(per_rep, per_rep$fraction), function(df) {
    data.frame(
      dataset       = DATASET,
      target        = TARGET,
      model         = MODEL,
      fraction      = df$fraction[1],
      n_train_median = median(df$n_train),
      n_reps        = nrow(df),
      r2_median     = median(df$r2, na.rm = TRUE),
      r2_mean       = mean(df$r2, na.rm = TRUE),
      r2_q25        = quantile(df$r2, 0.25, na.rm = TRUE),
      r2_q75        = quantile(df$r2, 0.75, na.rm = TRUE),
      r2_ci_lo      = quantile(df$r2, 0.025, na.rm = TRUE),
      r2_ci_hi      = quantile(df$r2, 0.975, na.rm = TRUE),
      rmse_median   = median(df$rmse, na.rm = TRUE),
      mae_median    = median(df$mae, na.rm = TRUE),
      stringsAsFactors = FALSE
    )
  }
))
rownames(summary_df) <- NULL

# ---- Plateau assessment ----------------------------------------------------
fracs_sorted <- sort(unique(summary_df$fraction))
if (length(fracs_sorted) >= 2) {
  r2_75  <- summary_df$r2_median[summary_df$fraction == 0.75]
  r2_100 <- summary_df$r2_median[summary_df$fraction == 1.0]
  delta_r2 <- r2_100 - r2_75
  plateaued <- abs(delta_r2) < PLATEAU_THRESH
  cat(sprintf("\nPlateau assessment (75%% -> 100%%): delta_R2 = %+.4f [%s]\n",
              delta_r2, if (plateaued) "PLATEAUED" else "STILL RISING"))
}

# ---- Save ------------------------------------------------------------------
out_dir <- file.path(PROJECT_ROOT, "outputs", "learning_curve")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

prefix <- paste0(DATASET, "_", TARGET)
write.csv(per_rep, file.path(out_dir, paste0(prefix, "_per_rep.csv")),
          row.names = FALSE)
write.csv(summary_df, file.path(out_dir, paste0(prefix, "_summary.csv")),
          row.names = FALSE)

cat(sprintf("\nSaved: %s\n", file.path(out_dir, paste0(prefix, "_per_rep.csv"))))
cat(sprintf("Saved: %s\n", file.path(out_dir, paste0(prefix, "_summary.csv"))))
cat("\nDone.\n")
