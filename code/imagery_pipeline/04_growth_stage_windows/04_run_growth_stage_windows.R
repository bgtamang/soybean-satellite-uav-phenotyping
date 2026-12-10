#!/usr/bin/env Rscript
###############################################################################
#                                                                             #
#   04_run_growth_stage_windows.R                                             #
#   Soybean Remote Sensing Pipeline -- Growth-stage window models: run script #
#                                                                             #
#   Runs the growth-stage window models locally (interactively or via         #
#   Rscript): loops over all combinations of datasets x growth stages x       #
#   targets, one after the other.                                             #
#                                                                             #
#   On HPC, use slurm/04_submit.sh instead -- it parallelizes across          #
#   combinations via SLURM array jobs.                                        #
#                                                                             #
#   Growth Stage Definitions:                                                 #
#     Boundaries from config$data$growth_stages:                              #
#       Vegetative:    DAP  0--45  (VE through V6/V7)                         #
#       Reproductive:  DAP 46--80  (R1 through R5/R6)                         #
#       Maturity:      DAP 81+     (R7 onward / senescence)                   #
#     Staging scale of Fehr & Caviness (1977); see config/config.R.           #
#                                                                             #
#   Datasets: SF_UAV, SF_SATELLITE, EF_UAV, EF_SATELLITE                      #
#   Growth stages: Vegetative, Reproductive, Maturity                         #
#   Targets: yield, peak_lai                                                  #
#                                                                             #
#   Author:  Bishal G. Tamang                                                 #
#                                                                             #
###############################################################################


# =============================================================================
# 1. SETUP
# =============================================================================

.get_script_dir <- function() {
  args <- commandArgs(trailingOnly = FALSE)
  file_arg <- grep("^--file=", args, value = TRUE)
  if (length(file_arg) > 0L) {
    return(dirname(normalizePath(sub("^--file=", "", file_arg[1L]),
                                 winslash = "/")))
  }
  return(getwd())
}

SCRIPT_DIR   <- .get_script_dir()
PROJECT_ROOT <- normalizePath(file.path(SCRIPT_DIR, ".."), winslash = "/",
                               mustWork = FALSE)

if (!file.exists(file.path(PROJECT_ROOT, "config", "config.R"))) {
  PROJECT_ROOT <- normalizePath(getwd(), winslash = "/")
}
if (!file.exists(file.path(PROJECT_ROOT, "config", "config.R"))) {
  stop("Cannot locate project root. Expected config/config.R under ",
       PROJECT_ROOT, call. = FALSE)
}

# Source configuration and utilities
source(file.path(PROJECT_ROOT, "config", "packages.R"))
source(file.path(PROJECT_ROOT, "config", "config.R"))
source(file.path(PROJECT_ROOT, "R", "utils_common.R"))
source_utilities(PROJECT_ROOT)

# Shared functions of the growth-stage window models
source(file.path(PROJECT_ROOT, "04_growth_stage_windows",
                 "04_shared_functions.R"))

load_packages(verbose = FALSE, exclude_groups = "spatial")

log_msg("=== Growth-stage window models: run script ===")


# =============================================================================
# 2. BUILD PARAMETER GRID
# =============================================================================
# All combinations of dataset x growth_stage x target

DATASETS      <- c("SF_UAV", "EF_UAV", "SF_SATELLITE", "EF_SATELLITE")
GROWTH_STAGES <- c("Vegetative", "Reproductive", "Maturity")
TARGETS       <- c("yield", "peak_lai")

param_grid <- expand.grid(
  dataset      = DATASETS,
  growth_stage = GROWTH_STAGES,
  target       = TARGETS,
  stringsAsFactors = FALSE
)

n_combos <- nrow(param_grid)
log_msg(paste0("Parameter grid: ", n_combos, " combinations"))
log_msg(paste0("  Datasets: ", paste(DATASETS, collapse = ", ")))
log_msg(paste0("  Growth stages: ", paste(GROWTH_STAGES, collapse = ", ")))
log_msg(paste0("  Targets: ", paste(TARGETS, collapse = ", ")))


# =============================================================================
# 3. INITIALIZE SESSION AND DIRECTORIES
# =============================================================================

output_dir <- CONFIG$paths$outputs_growth_stage_windows
ensure_dir(output_dir)

log_dir <- CONFIG$paths$outputs_logs
ensure_dir(log_dir)

init_session(CONFIG, log_dir = log_dir)


# =============================================================================
# 4. RUN ALL COMBINATIONS
# =============================================================================

total_start <- proc.time()
n_success   <- 0L
n_fail      <- 0L
n_skip      <- 0L

for (combo_i in seq_len(n_combos)) {

  ds <- param_grid$dataset[combo_i]
  gs <- param_grid$growth_stage[combo_i]
  tg <- param_grid$target[combo_i]

  log_msg(paste0("========== [", combo_i, "/", n_combos, "] ",
                  ds, " | ", gs, " | ", tg, " =========="))

  combo_start <- proc.time()

  # --- (a) Load data ----------------------------------------------------------
  data_file <- file.path(CONFIG$paths$data_processed,
                          paste0(ds, "_harmonized.csv"))

  if (!file.exists(data_file)) {
    log_msg(paste0("SKIPPING: data file not found: ", data_file),
            level = "WARN")
    n_skip <- n_skip + 1L
    next
  }

  data <- tryCatch(
    load_dataset(data_file, name = paste0(ds, " harmonized")),
    error = function(e) {
      log_msg(paste0("SKIPPING: failed to load ", ds, ": ",
                      conditionMessage(e)), level = "WARN")
      NULL
    }
  )

  if (is.null(data)) {
    n_skip <- n_skip + 1L
    next
  }

  # --- (b) Validate required columns -----------------------------------------
  required <- c("Plot_ID", "Spacing", "Leaf_type", "DAP", tg)
  missing_cols <- setdiff(required, colnames(data))
  if (length(missing_cols) > 0L) {
    log_msg(paste0("SKIPPING ", ds, ": missing columns ",
                    paste(missing_cols, collapse = ", ")),
            level = "WARN")
    n_skip <- n_skip + 1L
    next
  }

  # --- (c) Assign growth stages if needed -------------------------------------
  if (!"Growth_Stage" %in% colnames(data)) {
    data <- get_growth_stage_timepoints(data, CONFIG)
  }

  # --- (d) Prepare growth-stage aggregated data -------------------------------
  feature_cols <- identify_feature_cols(data, CONFIG)

  data_gs <- tryCatch(
    prepare_growth_stage_data(
      data         = data,
      feature_cols = feature_cols,
      growth_stage = gs,
      target_var   = tg,
      config       = CONFIG
    ),
    error = function(e) {
      log_msg(paste0("SKIPPING ", ds, " / ", gs, " / ", tg,
                      ": data prep failed: ", conditionMessage(e)),
              level = "WARN")
      NULL
    }
  )

  if (is.null(data_gs) || nrow(data_gs) < 10L) {
    log_msg(paste0("SKIPPING ", ds, " / ", gs, " / ", tg,
                    ": insufficient data (",
                    if (!is.null(data_gs)) nrow(data_gs) else 0, " plots)."),
            level = "WARN")
    n_skip <- n_skip + 1L
    next
  }

  # --- (e) Run pipeline -------------------------------------------------------
  ds_name  <- paste0(ds, "_", gs)
  log_file <- file.path(log_dir,
                         paste0("growth_stage_windows_", ds_name, "_", tg, ".log"))

  target_info <- list(
    label = tg,
    type  = if (tg == "yield") "yield"
            else if (tg == "peak_lai") "lai"
            else "unknown"
  )

  results <- tryCatch(
    run_growth_stage_pipeline(
      data         = data_gs,
      dataset_name = ds_name,
      growth_stage = gs,
      target_var   = tg,
      config       = CONFIG,
      log_file     = log_file
    ),
    error = function(e) {
      log_msg(paste0("PIPELINE FAILED for ", ds_name, " / ", tg, ": ",
                      conditionMessage(e)),
              level = "ERROR")
      NULL
    }
  )

  if (is.null(results)) {
    n_fail <- n_fail + 1L
    next
  }

  # --- (f) Save results -------------------------------------------------------
  save_window_results(results, output_dir, ds, gs, task_id = "local")

  combo_elapsed <- (proc.time() - combo_start)["elapsed"]
  log_msg(paste0("Completed: ", ds_name, " | ", tg, " | ",
                  format_duration(combo_elapsed)))
  n_success <- n_success + 1L

  # Free memory between combinations
  rm(data, data_gs, results)
  gc(verbose = FALSE)
}


# =============================================================================
# 5. RUN AGGREGATION
# =============================================================================

log_msg("--- Running the results aggregation of the growth-stage window models ---")

tryCatch(
  source(file.path(PROJECT_ROOT, "04_growth_stage_windows",
                   "04b_aggregate_results.R")),
  error = function(e) {
    log_msg(paste0("Aggregation failed: ", conditionMessage(e)),
            level = "ERROR")
  }
)


# =============================================================================
# 6. FINAL SUMMARY
# =============================================================================

total_elapsed <- (proc.time() - total_start)["elapsed"]

log_msg("=== Growth-stage window models: run script COMPLETE ===")
log_msg(paste0("  Combinations attempted: ", n_combos))
log_msg(paste0("  Succeeded:  ", n_success))
log_msg(paste0("  Failed:     ", n_fail))
log_msg(paste0("  Skipped:    ", n_skip))
log_msg(paste0("  Total time: ", format_duration(total_elapsed)))


###############################################################################
# END OF 04_run_growth_stage_windows.R
###############################################################################
