#!/usr/bin/env Rscript
###############################################################################
#
#   02a_single_date_modeling.R
#   Single-date models -- prediction of peak LAI and yield from one flight date
#
#   Predicts peak_lai or yield from spectral features of a SINGLE flight
#   date (each model x 50 repetitions).
#
#   Unlike the sampling-date models (03), which filter by LAI_TP_Matched and
#   predict the LAI of each sampling date, this script filters by the raw
#   Timepoint column and predicts the end-of-season traits (peak_lai, yield).
#
#   Invocation (HPC):
#     Rscript 02a_single_date_modeling.R
#     (reads DATASET, TARGET, TIMEPOINT from environment variables)
#
#   Invocation (local):
#     Rscript 02a_single_date_modeling.R --dataset SF_UAV \
#       --target yield --timepoint TP05
#
#   Author:  Bishal G. Tamang
#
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

source(file.path(PROJECT_ROOT, "config", "packages.R"))
source(file.path(PROJECT_ROOT, "config", "config.R"))

if (nchar(Sys.getenv("SLURM_JOB_ID", unset = "")) > 0L) {
  source(file.path(PROJECT_ROOT, "config", "config_hpc.R"))
}

source(file.path(PROJECT_ROOT, "R", "utils_common.R"))
source_utilities(PROJECT_ROOT)

# Shared functions of steps 02 and 03 (run_modeling_pipeline, save_model_results)
source(file.path(PROJECT_ROOT, "02_single_date_models",
                 "02_shared_functions.R"))

load_packages(verbose = FALSE, exclude_groups = "spatial")


# =============================================================================
# 2. PARSE ARGUMENTS
# =============================================================================

parse_single_date_args <- function() {
  args <- commandArgs(trailingOnly = TRUE)

  dataset   <- NULL
  target    <- NULL
  timepoint <- NULL

  i <- 1L
  while (i <= length(args)) {
    if (args[i] %in% c("--dataset", "-d") && i < length(args)) {
      dataset <- args[i + 1L]; i <- i + 2L
    } else if (args[i] %in% c("--target", "-t") && i < length(args)) {
      target <- args[i + 1L]; i <- i + 2L
    } else if (args[i] %in% c("--timepoint", "-tp") && i < length(args)) {
      timepoint <- args[i + 1L]; i <- i + 2L
    } else {
      i <- i + 1L
    }
  }

  # Fall back to environment variables
  if (is.null(dataset))   dataset   <- Sys.getenv("DATASET",   unset = "")
  if (is.null(target))    target    <- Sys.getenv("TARGET",    unset = "")
  if (is.null(timepoint)) timepoint <- Sys.getenv("TIMEPOINT", unset = "")

  # Validate
  if (nchar(dataset) == 0L) {
    stop("DATASET not specified. Use --dataset or set DATASET env var.",
         call. = FALSE)
  }
  if (nchar(target) == 0L) {
    stop("TARGET not specified. Use --target or set TARGET env var.",
         call. = FALSE)
  }
  if (nchar(timepoint) == 0L) {
    stop("TIMEPOINT not specified. Use --timepoint or set TIMEPOINT env var.",
         call. = FALSE)
  }

  valid_datasets <- c("SF_UAV", "EF_UAV", "SF_SATELLITE", "EF_SATELLITE")
  if (!dataset %in% valid_datasets) {
    stop("Invalid DATASET '", dataset, "'. Must be one of: ",
         paste(valid_datasets, collapse = ", "), call. = FALSE)
  }

  valid_targets <- c("yield", "peak_lai")
  if (!target %in% valid_targets) {
    stop("Invalid TARGET '", target, "'. Must be one of: ",
         paste(valid_targets, collapse = ", "), call. = FALSE)
  }

  list(dataset = dataset, target = target, timepoint = timepoint)
}

params    <- parse_single_date_args()
DATASET   <- params$dataset
TARGET    <- params$target
TIMEPOINT <- params$timepoint

log_msg(paste0("Single-date models | DATASET=", DATASET,
                " | TARGET=", TARGET, " | TIMEPOINT=", TIMEPOINT))


# =============================================================================
# 3. LOAD DATA
# =============================================================================

data_file <- file.path(CONFIG$paths$data_processed,
                        paste0(DATASET, "_harmonized.csv"))
data <- load_dataset(data_file, name = paste0(DATASET, " harmonized"))

validate_data_structure(data,
  required_cols = c("Plot_ID", "Spacing", "Leaf_type", "Timepoint", TARGET),
  name = DATASET
)


# =============================================================================
# 4. FILTER TO SINGLE FLIGHT DATE
# =============================================================================

# Filter by raw Timepoint (every flight), not LAI_TP_Matched (LAI-aligned only)
tp_data <- tryCatch(
  prepare_timepoint_data(data, "Timepoint", TIMEPOINT, TARGET, CONFIG),
  error = function(e) {
    log_msg(paste0("FAILED for timepoint '", TIMEPOINT, "': ",
                    conditionMessage(e)),
            level = "ERROR")
    NULL
  }
)

if (is.null(tp_data)) {
  log_msg("Exiting: no data for this timepoint.", level = "WARN")
  quit(save = "no", status = 0L)
}

if (tp_data$n_plots < 10L) {
  log_msg(paste0("Exiting: only ", tp_data$n_plots,
                  " plots (minimum 10 required)."),
          level = "WARN")
  quit(save = "no", status = 0L)
}


# =============================================================================
# 5. CAPTURE FLIGHT METADATA
# =============================================================================

flight_metadata <- list(
  timepoint        = TIMEPOINT,
  median_dap       = median(tp_data$data$DAP, na.rm = TRUE),
  acquisition_date = if ("Acquisition_Date" %in% colnames(tp_data$data))
                       unique(tp_data$data$Acquisition_Date)[1L] else NA,
  growth_stage     = if ("Growth_Stage" %in% colnames(tp_data$data))
                       unique(tp_data$data$Growth_Stage)[1L] else NA,
  n_plots          = tp_data$n_plots,
  n_features       = tp_data$n_features
)

log_msg(paste0("Flight: ", TIMEPOINT, " | DAP=", flight_metadata$median_dap,
                " | Date=", flight_metadata$acquisition_date,
                " | Stage=", flight_metadata$growth_stage,
                " | Plots=", flight_metadata$n_plots,
                " | Features=", flight_metadata$n_features))


# =============================================================================
# 6. RUN MODELING PIPELINE
# =============================================================================

output_dir <- file.path(CONFIG$paths$outputs, "single_date")
ensure_dir(output_dir)

log_dir <- CONFIG$paths$outputs_logs
ensure_dir(log_dir)

init_session(CONFIG, log_dir = log_dir)

ds_name  <- paste0(DATASET, "_", TIMEPOINT)
log_file <- file.path(log_dir,
                       paste0("single_date_", ds_name, "_", TARGET, ".log"))

target_info <- list(
  label = TARGET,
  type  = if (TARGET == "yield") "yield" else "lai"
)

results <- tryCatch(
  run_modeling_pipeline(
    data         = tp_data$data,
    dataset_name = ds_name,
    target_var   = TARGET,
    target_info  = target_info,
    config       = CONFIG,
    log_file     = log_file
  ),
  error = function(e) {
    log_msg(paste0("PIPELINE FAILED for ", ds_name, " / ", TARGET, ": ",
                    conditionMessage(e)),
            level = "ERROR")
    NULL
  }
)

if (is.null(results)) {
  log_msg("Pipeline returned NULL. Exiting.", level = "ERROR")
  quit(save = "no", status = 1L)
}


# =============================================================================
# 7. SAVE RESULTS
# =============================================================================

# Augment results with flight metadata
results$flight_metadata <- flight_metadata
results$step <- "single_date"

task_id <- Sys.getenv("SLURM_ARRAY_TASK_ID", unset = "local")
save_model_results(results, output_dir, ds_name, target_info, task_id)

log_msg(paste0("=== Single-date models COMPLETE === ", ds_name, " | ", TARGET,
                " | DAP=", flight_metadata$median_dap))


###############################################################################
# END OF 02a_single_date_modeling.R
###############################################################################
