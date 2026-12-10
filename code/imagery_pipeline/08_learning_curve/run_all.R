#!/usr/bin/env Rscript
###############################################################################
#   Learning curves of ridge regression for the 8 dataset x target combinations
#   (50 repetitions each). Results go to outputs/learning_curve/ of the project
#   folder. Set SKIP_EXISTING = TRUE to skip combinations that already have results.
#
#   Usage:  Rscript run_all.R
###############################################################################

SKIP_EXISTING <- TRUE

MODELS <- "ridge"

# ---- Combinations ----------------------------------------------------------
DATASETS <- c("SF_UAV", "EF_UAV", "SF_SATELLITE", "EF_SATELLITE")
TARGETS  <- c("peak_lai", "yield")

SCRIPT_DIR <- tryCatch({
  a <- commandArgs(trailingOnly = FALSE)
  file_arg <- grep("^--file=", a, value = TRUE)
  if (length(file_arg) > 0L)
    dirname(normalizePath(sub("^--file=", "", file_arg[1L]), winslash = "/"))
  else getwd()
}, error = function(e) getwd())

cat(sprintf("=== Learning Curve Runner ===\n"))
cat(sprintf("Models:  %s\n", paste(MODELS, collapse = ", ")))
cat(sprintf("Skip existing: %s\n\n", SKIP_EXISTING))

n_total <- length(MODELS) * length(DATASETS) * length(TARGETS)
n_run   <- 0L
n_skip  <- 0L
t0 <- proc.time()

for (mdl in MODELS) {
  script_path <- file.path(SCRIPT_DIR, mdl, "run_learning_curve.R")
  if (!file.exists(script_path)) {
    cat(sprintf("WARNING: Script not found: %s\n", script_path))
    next
  }

  for (ds in DATASETS) {
    for (tgt in TARGETS) {

      # Check if results already exist
      summary_file <- file.path(SCRIPT_DIR, "..", "outputs", "learning_curve",
                                paste0(ds, "_", tgt, "_summary.csv"))
      if (SKIP_EXISTING && file.exists(summary_file)) {
        cat(sprintf("  [SKIP] %s | %s | %s  (results exist)\n", mdl, ds, tgt))
        n_skip <- n_skip + 1L
        next
      }

      cat(sprintf("\n--- Running: %s | %s | %s ---\n", mdl, ds, tgt))

      # Set variables and source the script in a clean-ish environment
      DATASET <- ds
      TARGET  <- tgt
      tryCatch(
        source(script_path, local = FALSE),
        error = function(e) {
          cat(sprintf("  ERROR: %s | %s | %s: %s\n", mdl, ds, tgt,
                      conditionMessage(e)))
        }
      )
      n_run <- n_run + 1L
    }
  }
}

elapsed <- (proc.time() - t0)["elapsed"]
cat(sprintf("\n=== Complete: %d run, %d skipped, %d total (%.1f min) ===\n",
            n_run, n_skip, n_total, elapsed / 60))
