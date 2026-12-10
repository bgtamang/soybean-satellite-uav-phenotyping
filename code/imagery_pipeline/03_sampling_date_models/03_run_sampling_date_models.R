#!/usr/bin/env Rscript
###############################################################################
#                                                                             #
#   03_run_sampling_date_models.R                                             #
#   Soybean Remote Sensing Pipeline -- Sampling-date models: run script       #
#                                                                             #
#   Run script that either:                                                   #
#     (a) On HPC/SLURM: prints instructions for submitting array jobs via     #
#         slurm/03_submit.sh                                                  #
#     (b) Locally: runs all dataset x target x timepoint combinations         #
#         sequentially                                                        #
#                                                                             #
#   The sampling-date models comprise:                                        #
#     - LAI models of each sampling date (03a_sampling_date_modeling.R)       #
#     - Post-processing aggregation       (03b_aggregate_results.R)           #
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
  stop("Cannot locate project root.", call. = FALSE)
}

source(file.path(PROJECT_ROOT, "config", "packages.R"))
source(file.path(PROJECT_ROOT, "config", "config.R"))

if (nchar(Sys.getenv("SLURM_JOB_ID", unset = "")) > 0L) {
  source(file.path(PROJECT_ROOT, "config", "config_hpc.R"))
}

source(file.path(PROJECT_ROOT, "R", "utils_common.R"))
source_utilities(PROJECT_ROOT)
source(file.path(PROJECT_ROOT, "02_single_date_models",
                 "02_shared_functions.R"))
load_packages(verbose = FALSE)


# =============================================================================
# 2. DEFINE THE PARAMETER GRID
# =============================================================================
# The sampling-date models cover (single-platform only, no COMBINED):
#   Per-TP LAI: 4 datasets x 10 LAI timepoints = 40 jobs
#
# For each LAI measurement timepoint (TP01-TP10), select spectral observations
# whose acquisition date falls within the 5-day DAP tolerance of that LAI
# measurement date (via LAI_TP_Matched column set by 01b_temporal_mapping.R).
# Predict LAI_TPxx from DAP-aligned spectral data.  This is the standard RS
# approach: predict current LAI from current spectral.  When multiple flights
# align to the same LAI timepoint, only the closest (smallest DAP_Difference)
# is kept per plot.
#
# Note: yield/peak_lai prediction from individual flights is done by the
# single-date models (02_single_date_models/).

# Single-platform datasets only (no COMBINED)
datasets <- c("SF_UAV", "EF_UAV", "SF_SATELLITE", "EF_SATELLITE")

# Find available LAI-matched timepoints per dataset.
# Returns unique non-NA values of LAI_TP_Matched (e.g., "TP01" through "TP10"),
# which represent LAI measurement dates that have temporally aligned spectral data.
find_lai_timepoints <- function(dataset) {
  data_file <- file.path(CONFIG$paths$data_processed,
                          paste0(dataset, "_harmonized.csv"))
  if (!file.exists(data_file)) {
    log_msg(paste0("Data file not found for ", dataset, ": ", data_file),
            level = "WARN")
    return(character(0))
  }
  data <- tryCatch(
    utils::read.csv(data_file, stringsAsFactors = FALSE),
    error = function(e) {
      log_msg(paste0("Failed to read ", data_file, ": ", conditionMessage(e)),
              level = "WARN")
      return(data.frame())
    }
  )
  if (!"LAI_TP_Matched" %in% colnames(data)) return(character(0))
  tps <- unique(data$LAI_TP_Matched)
  tps <- tps[!is.na(tps) & nchar(tps) > 0]
  sort(tps)
}

log_msg("Building the parameter grid of the sampling-date models...")

# Build the grid
grid_rows <- list()
task_counter <- 0L

# --- Per-timepoint LAI jobs ---
# For each LAI timepoint (TP01-TP10), predict LAI_TPxx from DAP-aligned
# spectral data (filtered via LAI_TP_Matched).
for (ds in datasets) {
  lai_tps <- find_lai_timepoints(ds)
  if (length(lai_tps) == 0L) {
    log_msg(paste0("No LAI-matched timepoints for ", ds, ". Skipping per-TP LAI."),
            level = "WARN")
    next
  }
  # Read column names to check which LAI_TPxx columns exist
  tp_check_file <- file.path(CONFIG$paths$data_processed,
                              paste0(ds, "_harmonized.csv"))
  tp_check_data <- tryCatch(
    utils::read.csv(tp_check_file, nrows = 1, stringsAsFactors = FALSE),
    error = function(e) data.frame()
  )
  for (tp in lai_tps) {
    # Per-timepoint LAI target: LAI_TPxx
    # TP01 -> LAI_TP01, TP10 -> LAI_TP10
    # Only create this task if the LAI column exists in the data
    lai_col <- paste0("LAI_", tp)
    if (lai_col %in% colnames(tp_check_data)) {
      task_counter <- task_counter + 1L
      grid_rows[[task_counter]] <- data.frame(
        task_id   = task_counter,
        dataset   = ds,
        target    = lai_col,
        timepoint = tp,
        type      = "per_tp_lai",
        stringsAsFactors = FALSE
      )
    }
  }
}

if (length(grid_rows) == 0L) {
  stop("No parameter grid rows generated. Check that data files exist.",
       call. = FALSE)
}

param_grid <- do.call(rbind, grid_rows)
rownames(param_grid) <- NULL

log_msg(paste0("Parameter grid: ", nrow(param_grid), " tasks (",
                sum(param_grid$type == "per_tp_lai"), " per-TP LAI)."))

# Save the parameter grid for reference
grid_path <- file.path(CONFIG$paths$outputs_sampling_date, "sampling_date_parameter_grid.csv")
ensure_dir(dirname(grid_path))
utils::write.csv(param_grid, file = grid_path, row.names = FALSE)
log_msg(paste0("Parameter grid saved to: ", grid_path))


# =============================================================================
# 3. DETECT ENVIRONMENT AND EXECUTE
# =============================================================================

env <- detect_environment()

if (env == "slurm") {

  # ==========================================================================
  # HPC / SLURM MODE: Print instructions
  # ==========================================================================
  message("")
  message("===================================================================")
  message("  Sampling-date models: HPC / SLURM execution mode")
  message("===================================================================")
  message("")
  message("  Parameter grid has ", nrow(param_grid), " tasks.")
  message("  To submit all tasks as a SLURM array job, run:")
  message("")
  message("    # Step 1: Generate per-task R scripts")
  message("    bash 03_sampling_date_models/slurm/03_script_generator.sh")
  message("")
  message("    # Step 2: Submit the array job")
  message("    sbatch 03_sampling_date_models/slurm/03_submit.sh")
  message("")
  message("    # Step 3: After ALL array jobs complete, aggregate results")
  message("    sbatch 03_sampling_date_models/slurm/03_aggregate.sh")
  message("")
  message("  Or submit aggregation with dependency:")
  message("    JOB_ID=$(sbatch --parsable 03_sampling_date_models/slurm/03_submit.sh)")
  message("    sbatch --dependency=afterok:$JOB_ID 03_sampling_date_models/slurm/03_aggregate.sh")
  message("")
  message("===================================================================")
  message("")

} else {

  # ==========================================================================
  # LOCAL MODE: Run all tasks sequentially
  # ==========================================================================
  log_msg("Running the sampling-date models locally (sequential execution).")
  log_msg(paste0("Total tasks: ", nrow(param_grid)))

  total_start <- proc.time()

  for (i in seq_len(nrow(param_grid))) {
    row <- param_grid[i, ]

    log_msg(paste0("--- Task ", i, "/", nrow(param_grid), ": ",
                    row$dataset, " | ", row$target, " | ",
                    row$timepoint, " (", row$type, ") ---"))

    task_start <- proc.time()

    # --- Per-Timepoint LAI ---
    # Filter on LAI_TP_Matched (DAP-aligned) to get spectral observations
    # that are temporally aligned to this LAI measurement date.
    tryCatch({
      data_file <- file.path(CONFIG$paths$data_processed,
                              paste0(row$dataset, "_harmonized.csv"))
      data <- load_dataset(data_file, name = row$dataset)

      tp_data <- prepare_timepoint_data(data, "LAI_TP_Matched",
                                         row$timepoint,
                                         row$target, CONFIG)

      if (tp_data$n_plots < 10L) {
        log_msg(paste0("  SKIPPED: only ", tp_data$n_plots, " plots."),
                level = "WARN")
        next
      }

      target_info <- list(
        label = row$target,
        type  = "lai_individual"
      )

      ds_name    <- paste0(row$dataset, "_LAI_", row$timepoint)
      output_dir <- file.path(CONFIG$paths$outputs_sampling_date,
                              "individual_timepoints")
      log_file   <- file.path(CONFIG$paths$outputs_logs,
                              paste0("sampling_date_", ds_name, ".log"))

      results <- run_modeling_pipeline(tp_data$data, ds_name, row$target,
                                        target_info, CONFIG, log_file)
      save_model_results(results, output_dir, ds_name, target_info, "local")

    }, error = function(e) {
      log_msg(paste0("  FAILED: ", conditionMessage(e)), level = "ERROR")
    })

    task_elapsed <- (proc.time() - task_start)["elapsed"]
    log_msg(paste0("  Task ", i, " completed in ",
                    format_duration(task_elapsed)))
  }

  # --- Run post-processing aggregation ----------------------------------------
  log_msg("Running post-processing aggregation...")
  tryCatch({
    source(file.path(PROJECT_ROOT, "03_sampling_date_models",
                     "03b_aggregate_results.R"))
  }, error = function(e) {
    log_msg(paste0("Post-processing aggregation failed: ",
                    conditionMessage(e)),
            level = "ERROR")
  })

  total_elapsed <- (proc.time() - total_start)["elapsed"]
  log_msg(paste0("=== Sampling-date models COMPLETE (local) === ",
                  nrow(param_grid), " tasks | ",
                  format_duration(total_elapsed)))
}


###############################################################################
# END OF 03_run_sampling_date_models.R
###############################################################################
