#!/usr/bin/env Rscript
###############################################################################
#                                                                             #
#   05_run_growth_stage_means.R                                               #
#   Soybean Remote Sensing Pipeline -- Growth-stage mean models: run script   #
#                                                                             #
#   OOF stacking on the growth-stage means of the spectral features.          #
#   Uses per-platform harmonized data (all available timepoints) for          #
#   UAV and Satellite separately, plus a COMBINED stream that merges both     #
#   platforms' growth-stage features (early fusion).                          #
#                                                                             #
#   Aggregates the spectral features by growth stage (mean only), with all    #
#   three stages (Vegetative, Reproductive, Maturity) for both targets.       #
#                                                                             #
#   This script either:                                                       #
#     (a) On HPC/SLURM: prints instructions for submitting array jobs         #
#     (b) Locally: runs all combinations sequentially                         #
#                                                                             #
#   12 tasks total:                                                           #
#     Tasks 1-8:   Per-platform baselines                                     #
#                  2 locations x 2 platforms (UAV, SATELLITE) x 2 targets     #
#     Tasks 9-12:  Cross-platform combination (UAV + SATELLITE merged)        #
#                  2 locations x 2 targets                                    #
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
  stop("Cannot locate project root. Looked for config/config.R.", call. = FALSE)
}

source(file.path(PROJECT_ROOT, "config", "packages.R"))
source(file.path(PROJECT_ROOT, "config", "config.R"))

if (nchar(Sys.getenv("SLURM_JOB_ID", unset = "")) > 0L) {
  source(file.path(PROJECT_ROOT, "config", "config_hpc.R"))
}

source(file.path(PROJECT_ROOT, "R", "utils_common.R"))
source_utilities(PROJECT_ROOT)
source(file.path(PROJECT_ROOT, "05_growth_stage_means",
                 "05_shared_functions.R"))
load_packages(verbose = FALSE, exclude_groups = "spatial")


# =============================================================================
# 2. DEFINE THE PARAMETER GRID
# =============================================================================
# Per-platform harmonized data (all available timepoints).
# Three streams: UAV (baseline), SATELLITE (baseline), COMBINED (fusion).
# Features: the mean of each feature within each growth stage.
#   Per-platform: 2 locations x 2 platforms x 2 targets = 8 tasks
#   Combined:     2 locations x 2 targets              = 4 tasks
#   Total: 12 tasks

LOCATIONS <- c("SF", "EF")
PLATFORMS <- c("UAV", "SATELLITE", "COMBINED")
TARGETS   <- c("yield", "peak_lai")

log_msg("Building the parameter grid of the growth-stage mean models...")

grid_rows <- list()
task_counter <- 0L

for (loc in LOCATIONS) {
  for (plat in PLATFORMS) {
    for (tg in TARGETS) {
      task_counter <- task_counter + 1L
      grid_rows[[task_counter]] <- data.frame(
        task_id  = task_counter,
        location = loc,
        platform = plat,
        target   = tg,
        stringsAsFactors = FALSE
      )
    }
  }
}

param_grid <- do.call(rbind, grid_rows)
rownames(param_grid) <- NULL

n_tasks <- nrow(param_grid)
log_msg(paste0("Parameter grid: ", n_tasks, " tasks (",
                length(LOCATIONS), " locations x ",
                length(PLATFORMS), " platforms x ",
                length(TARGETS), " targets)."))

# Save parameter grid for reference
grid_path <- file.path(CONFIG$paths$outputs_growth_stage_means,
                        "growth_stage_means_parameter_grid.csv")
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
  message("  Growth-stage mean models: HPC / SLURM execution mode")
  message("===================================================================")
  message("")
  message("  Tasks: ", n_tasks, " (8 per-platform + 4 combined)")
  message("")
  message("  To submit all tasks as a SLURM array job, run:")
  message("")
  message("    # Step 1: Generate per-task job scripts")
  message("    bash 05_growth_stage_means/slurm/05_script_generator.sh")
  message("")
  message("    # Step 2: Submit the array job")
  message("    sbatch --array=1-", n_tasks, " 05_growth_stage_means/slurm/05_submit.sh")
  message("")
  message("    # Step 3: After ALL array jobs complete, aggregate results")
  message("    sbatch 05_growth_stage_means/slurm/05_aggregate.sh")
  message("")
  message("===================================================================")
  message("")

} else {

  # ==========================================================================
  # LOCAL MODE: Run all tasks sequentially
  # ==========================================================================
  log_msg("Running the growth-stage mean models locally (sequential execution).")
  log_msg(paste0("Total tasks: ", n_tasks))

  total_start <- proc.time()
  n_success   <- 0L
  n_fail      <- 0L
  n_skip      <- 0L

  for (i in seq_len(n_tasks)) {
    row <- param_grid[i, ]

    log_msg(paste0("========== [", i, "/", n_tasks, "] ",
                    row$location, " | ", row$platform, " | ",
                    row$target, " =========="))

    task_start <- proc.time()

    tryCatch({

      if (row$platform == "COMBINED") {
        # --- COMBINED: merge UAV + SATELLITE growth-stage features ---
        data <- prepare_combined_growth_stage_aggregation(
          location   = row$location,
          target_var = row$target,
          config     = CONFIG
        )
      } else {
        # --- Per-platform: load single platform ---
        data_file <- file.path(CONFIG$paths$data_processed,
                                paste0(row$location, "_", row$platform,
                                       "_harmonized.csv"))

        if (!file.exists(data_file)) {
          log_msg(paste0("SKIPPING: data file not found: ", data_file),
                  level = "WARN")
          n_skip <- n_skip + 1L
          next
        }

        data <- load_dataset(data_file,
                             name = paste0(row$location, "_", row$platform))

        # Remove NA target
        na_target <- is.na(data[[row$target]])
        if (any(na_target)) {
          log_msg(paste0("Removed ", sum(na_target),
                          " rows with NA in '", row$target, "'."))
          data <- data[!na_target, , drop = FALSE]
        }

        if (nrow(data) < 20L) {
          log_msg(paste0("SKIPPED: only ", nrow(data), " rows."),
                  level = "WARN")
          n_skip <- n_skip + 1L
          next
        }

        # Growth-stage mean aggregation
        data <- prepare_growth_stage_mean_aggregation(data, row$target, CONFIG)
      }

      if (nrow(data) < 20L) {
        log_msg(paste0("SKIPPED after aggregation: only ", nrow(data),
                        " plots."), level = "WARN")
        n_skip <- n_skip + 1L
        next
      }

      log_msg(paste0("Aggregated data: ", nrow(data), " plots x ",
                      ncol(data), " columns."))

      # --- Run pipeline ---
      ds_name    <- paste0(row$location, "_", row$platform)
      output_dir <- CONFIG$paths$outputs_growth_stage_means
      log_file   <- file.path(CONFIG$paths$outputs_logs,
                              paste0("growth_stage_means_", ds_name, "_",
                                     row$target, ".log"))

      # Checkpoint directory for resume-on-failure
      cp_dir <- file.path(output_dir, "checkpoints")

      results <- run_meta_modeling_pipeline(
        data           = data,
        dataset_name   = ds_name,
        target_var     = row$target,
        config         = CONFIG,
        log_file       = log_file,
        platform       = row$platform,
        checkpoint_dir = cp_dir
      )

      # --- Save results ---
      save_results(results, output_dir, ds_name, row$target)
      n_success <- n_success + 1L

    }, error = function(e) {
      log_msg(paste0("FAILED: ", conditionMessage(e)), level = "ERROR")
      n_fail <<- n_fail + 1L
    })

    task_elapsed <- (proc.time() - task_start)["elapsed"]
    log_msg(paste0("Task ", i, " completed in ",
                    format_duration(task_elapsed)))

    # Free memory between tasks
    rm(data)
    gc(verbose = FALSE)
  }

  # --- Run post-processing aggregation ----------------------------------------
  log_msg("--- Running post-processing aggregation ---")
  tryCatch({
    source(file.path(PROJECT_ROOT, "05_growth_stage_means",
                     "05c_aggregate_results.R"))
  }, error = function(e) {
    log_msg(paste0("Post-processing aggregation failed: ",
                    conditionMessage(e)),
            level = "ERROR")
  })

  total_elapsed <- (proc.time() - total_start)["elapsed"]
  log_msg("=== Growth-stage mean models: run script COMPLETE ===")
  log_msg(paste0("  Tasks:      ", n_tasks))
  log_msg(paste0("  Succeeded:  ", n_success))
  log_msg(paste0("  Failed:     ", n_fail))
  log_msg(paste0("  Skipped:    ", n_skip))
  log_msg(paste0("  Total time: ", format_duration(total_elapsed)))
}


###############################################################################
# END OF 05_run_growth_stage_means.R
###############################################################################
