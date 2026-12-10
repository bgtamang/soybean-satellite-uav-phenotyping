#!/usr/bin/env Rscript
###############################################################################
#                                                                             #
#   03a_sampling_date_modeling.R                                              #
#   Soybean Remote Sensing Pipeline -- Sampling-date models                   #
#                                                                             #
#   Trains the models on the spectral features matched to one LAI sampling    #
#   date (LAI_TP_Matched) and predicts the target, in this step the LAI of    #
#   that date (LAI_TP01..LAI_TP10).                                           #
#                                                                             #
#   Invocation (HPC):                                                         #
#     Rscript 03a_sampling_date_modeling.R                                    #
#     (reads DATASET, TARGET, TIMEPOINT from environment variables)           #
#                                                                             #
#   Invocation (local):                                                       #
#     Rscript 03a_sampling_date_modeling.R --dataset SF_UAV \                 #
#       --target LAI_TP03 --timepoint TP03                                    #
#                                                                             #
#   Environment variables (HPC):                                              #
#     DATASET     : one of SF_UAV, EF_UAV, SF_SATELLITE, EF_SATELLITE         #
#     TARGET      : one of yield, peak_lai, LAI_TP01..LAI_TP10                #
#     TIMEPOINT   : e.g., TP01, TP02, ..., TP10 (or "all" for all TPs)        #
#                                                                             #
#   Author:  Bishal G. Tamang                                                 #
#                                                                             #
###############################################################################


# =============================================================================
# 1. SETUP: Locate project root and source dependencies
# =============================================================================

# Determine project root by walking up from this script's directory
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

# Fallback: check for config/config.R from working directory
if (!file.exists(file.path(PROJECT_ROOT, "config", "config.R"))) {
  PROJECT_ROOT <- normalizePath(getwd(), winslash = "/")
}
if (!file.exists(file.path(PROJECT_ROOT, "config", "config.R"))) {
  stop("Cannot locate project root. Expected config/config.R under ",
       PROJECT_ROOT, call. = FALSE)
}

# Source configuration
source(file.path(PROJECT_ROOT, "config", "packages.R"))
source(file.path(PROJECT_ROOT, "config", "config.R"))

# Apply HPC overrides if running on SLURM
if (nchar(Sys.getenv("SLURM_JOB_ID", unset = "")) > 0L) {
  source(file.path(PROJECT_ROOT, "config", "config_hpc.R"))
}

# Source all utility files
source(file.path(PROJECT_ROOT, "R", "utils_common.R"))
source_utilities(PROJECT_ROOT)

# Shared functions of steps 02 and 03
source(file.path(PROJECT_ROOT, "02_single_date_models",
                 "02_shared_functions.R"))

# Load required packages
load_packages(verbose = FALSE)


# =============================================================================
# 2. PARSE ARGUMENTS
# =============================================================================

parse_sampling_date_args <- function() {
  # Priority: command-line args > environment variables > defaults

  args <- commandArgs(trailingOnly = TRUE)

  # Parse named args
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
    timepoint <- "all"
  }

  # Validate dataset
  valid_datasets <- c("SF_UAV", "EF_UAV", "SF_SATELLITE", "EF_SATELLITE")
  if (!dataset %in% valid_datasets) {
    stop("Invalid DATASET '", dataset, "'. Must be one of: ",
         paste(valid_datasets, collapse = ", "), call. = FALSE)
  }

  # Validate target
  valid_targets <- CONFIG$data$target_variables
  if (!target %in% valid_targets) {
    stop("Invalid TARGET '", target, "'. Must be one of: ",
         paste(valid_targets, collapse = ", "), call. = FALSE)
  }

  list(dataset = dataset, target = target, timepoint = timepoint)
}

params <- parse_sampling_date_args()
DATASET   <- params$dataset
TARGET    <- params$target
TIMEPOINT <- params$timepoint

log_msg(paste0("Sampling-date models | DATASET=", DATASET,
                " | TARGET=", TARGET, " | TIMEPOINT=", TIMEPOINT))


# =============================================================================
# 3. LOAD DATA
# =============================================================================

data_file <- file.path(CONFIG$paths$data_processed,
                        paste0(DATASET, "_harmonized.csv"))
data <- load_dataset(data_file, name = paste0(DATASET, " harmonized"))

# Validate required columns
validate_data_structure(data,
  required_cols = c("Plot_ID", "Spacing", "Leaf_type", "LAI_TP_Matched", TARGET),
  name = DATASET
)


# =============================================================================
# 4. DETERMINE TIMEPOINTS
# =============================================================================
# Use LAI_TP_Matched (DAP-aligned nearest-neighbor match to LAI measurement
# dates) rather than raw Timepoint (per-platform folder numbering).

available_timepoints <- sort(unique(data$LAI_TP_Matched))
available_timepoints <- available_timepoints[!is.na(available_timepoints) &
                                              nchar(available_timepoints) > 0]
log_msg(paste0("Available LAI-matched timepoints: ",
                paste(available_timepoints, collapse = ", ")))

if (TIMEPOINT == "all") {
  timepoints_to_run <- available_timepoints
} else {
  if (!TIMEPOINT %in% available_timepoints) {
    stop("Requested timepoint '", TIMEPOINT,
         "' not found in LAI_TP_Matched. Available: ",
         paste(available_timepoints, collapse = ", "), call. = FALSE)
  }
  timepoints_to_run <- TIMEPOINT
}


# =============================================================================
# 5. BUILD TARGET INFO
# =============================================================================

target_info <- list(
  label = TARGET,
  type  = if (TARGET == "yield") "yield"
          else if (TARGET == "peak_lai") "lai"
          else if (grepl("^LAI_TP", TARGET)) "lai_individual"
          else "unknown"
)


# =============================================================================
# 6. RUN MODELING FOR EACH TIMEPOINT
# =============================================================================

output_dir <- file.path(CONFIG$paths$outputs_sampling_date, "individual_timepoints")
ensure_dir(output_dir)

log_dir <- CONFIG$paths$outputs_logs
ensure_dir(log_dir)

# Initialize session
init_session(CONFIG, log_dir = log_dir)

total_start <- proc.time()

for (tp in timepoints_to_run) {

  tp_start <- proc.time()

  log_msg(paste0("========== Processing: ", DATASET, " | ", TARGET,
                  " | Timepoint: ", tp, " =========="))

  # (a) Prepare timepoint data
  tp_data <- tryCatch(
    prepare_timepoint_data(data, "LAI_TP_Matched", tp, TARGET, CONFIG),
    error = function(e) {
      log_msg(paste0("SKIPPING timepoint '", tp, "': ", conditionMessage(e)),
              level = "WARN")
      NULL
    }
  )

  if (is.null(tp_data)) next

  # Check minimum observations
  if (tp_data$n_plots < 10L) {
    log_msg(paste0("SKIPPING timepoint '", tp, "': only ", tp_data$n_plots,
                    " plots (minimum 10 required)."),
            level = "WARN")
    next
  }

  # (b) Define dataset name and log file
  ds_name  <- paste0(DATASET, "_", tp)
  log_file <- file.path(log_dir,
                         paste0("sampling_date_", ds_name, "_", TARGET, ".log"))

  # (c) Run the full modeling pipeline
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

  if (is.null(results)) next

  # (d) Save results
  task_id <- Sys.getenv("SLURM_ARRAY_TASK_ID", unset = "local")
  save_model_results(results, output_dir, ds_name, target_info, task_id)

  tp_elapsed <- (proc.time() - tp_start)["elapsed"]
  log_msg(paste0("Completed: ", ds_name, " | ", TARGET,
                  " | ", format_duration(tp_elapsed)))
}

total_elapsed <- (proc.time() - total_start)["elapsed"]
log_msg(paste0("=== Sampling-date models COMPLETE === ",
                DATASET, " | ", TARGET, " | ",
                length(timepoints_to_run), " timepoints | ",
                format_duration(total_elapsed)))


###############################################################################
# END OF 03a_sampling_date_modeling.R
###############################################################################
