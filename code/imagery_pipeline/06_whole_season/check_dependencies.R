#!/usr/bin/env Rscript
###############################################################################
#   Whole-season models: dependency check.
#   Sources every file the whole-season tasks need, confirms the key functions
#   exist, checks the harmonized inputs are present, and runs the WHOLE-SEASON
#   aggregation on ONE per-platform and ONE combined dataset (cheap) -- WITHOUT
#   running the 50-rep stacking pipeline.
#
#   Run from the project root on the cluster:
#     module load R   # the R module of your cluster
#     Rscript 06_whole_season/check_dependencies.R
###############################################################################

PROJECT_ROOT <- normalizePath(getwd(), winslash = "/")
if (!file.exists(file.path(PROJECT_ROOT, "config", "config.R"))) {
  stop("Run this from the project root (where config/config.R lives).")
}
ok <- function(msg) cat("  OK    ", msg, "\n")
bad <- function(msg) cat("  MISS  ", msg, "\n")

cat("=== 1. Sourced R dependencies ===\n")
deps <- c("config/packages.R", "config/config.R", "R/utils_common.R",
          "02_single_date_models/02_shared_functions.R",
          "05_growth_stage_means/05_shared_functions.R",
          "06_whole_season/06_whole_season_functions.R")
for (d in deps) if (file.exists(file.path(PROJECT_ROOT, d))) ok(d) else bad(d)

# Actually source them (this also surfaces package problems)
source(file.path(PROJECT_ROOT, "config", "packages.R"))
source(file.path(PROJECT_ROOT, "config", "config.R"))
source(file.path(PROJECT_ROOT, "R", "utils_common.R"))
source_utilities(PROJECT_ROOT)
source(file.path(PROJECT_ROOT, "02_single_date_models", "02_shared_functions.R"))
source(file.path(PROJECT_ROOT, "05_growth_stage_means", "05_shared_functions.R"))
source(file.path(PROJECT_ROOT, "06_whole_season", "06_whole_season_functions.R"))
load_packages(verbose = FALSE, exclude_groups = "spatial")

cat("\n=== 2. Required functions defined ===\n")
fns <- c("prepare_temporal_aggregation", "prepare_combined_temporal_aggregation",
         "run_meta_modeling_pipeline", "save_results", "load_dataset")
for (f in fns) if (exists(f, mode = "function")) ok(f) else bad(paste(f, "NOT FOUND"))

cat("\n=== 3. Harmonized input files ===\n")
for (ds in c("SF_UAV","EF_UAV","SF_SATELLITE","EF_SATELLITE")) {
  f <- file.path(CONFIG$paths$data_processed, paste0(ds, "_harmonized.csv"))
  if (file.exists(f)) ok(f) else bad(f)
}

cat("\n=== 4. Whole-season aggregation dry-run (no stacking) ===\n")
dtest <- tryCatch({
  d <- load_dataset(file.path(CONFIG$paths$data_processed, "SF_UAV_harmonized.csv"),
                    name = "SF_UAV")
  d <- d[!is.na(d$peak_lai), , drop = FALSE]
  prepare_temporal_aggregation(d, "peak_lai", CONFIG, growth_stage = NULL)
}, error = function(e) { cat("  ERROR (per-platform agg):", conditionMessage(e), "\n"); NULL })
if (!is.null(dtest)) ok(sprintf("SF_UAV peak_lai whole-season: %d plots x %d cols",
                                nrow(dtest), ncol(dtest)))

ctest <- tryCatch(prepare_combined_temporal_aggregation("SF", "peak_lai", CONFIG),
                  error = function(e) { cat("  ERROR (combined agg):", conditionMessage(e), "\n"); NULL })
if (!is.null(ctest)) ok(sprintf("SF_COMBINED peak_lai whole-season: %d plots x %d cols",
                                nrow(ctest), ncol(ctest)))

cat("\n=== 5. Output dir writable ===\n")
od <- file.path(PROJECT_ROOT, "outputs", "whole_season")
ensure_dir(od)
if (dir.exists(od)) ok(od) else bad(od)

cat("\n=== DEPENDENCY CHECK DONE ===\n")
cat("If everything above says OK, the array job will run.\n")
