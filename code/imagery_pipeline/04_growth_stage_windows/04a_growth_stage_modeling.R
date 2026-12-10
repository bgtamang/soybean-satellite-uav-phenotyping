#!/usr/bin/env Rscript
###############################################################################
#                                                                             #
#   04a_growth_stage_modeling.R                                               #
#   Soybean Remote Sensing Pipeline -- Growth-stage window models             #
#                                                                             #
#   Executable script that aggregates spectral features within soybean        #
#   growth stages (Vegetative, Reproductive, Maturity) and trains the         #
#   models to predict yield or peak LAI.                                      #
#                                                                             #
#   Growth Stage Definitions:                                                 #
#     Boundaries are read from config$data$growth_stages:                     #
#       Vegetative:    DAP  0--45  (VE through V6/V7)                         #
#       Reproductive:  DAP 46--80  (R1 through R5/R6)                         #
#       Maturity:      DAP 81+     (R7 onward / senescence)                   #
#     Staging scale of Fehr & Caviness (1977); see config/config.R.           #
#                                                                             #
#   Datasets:                                                                 #
#     SF_UAV, SF_SATELLITE, EF_UAV, EF_SATELLITE                              #
#                                                                             #
#   Growth stages:                                                            #
#     Vegetative, Reproductive, Maturity                                      #
#                                                                             #
#   Targets:                                                                  #
#     yield, peak_lai                                                         #
#                                                                             #
#   Invocation (HPC):                                                         #
#     Rscript 04a_growth_stage_modeling.R                                     #
#     (reads DATASET, TARGET, GROWTH_STAGE from env vars, or from             #
#      SLURM_ARRAY_TASK_ID mapped to a parameter grid)                        #
#                                                                             #
#   Invocation (local):                                                       #
#     Rscript 04a_growth_stage_modeling.R --dataset SF_UAV \                  #
#       --target yield --growth_stage Vegetative                              #
#                                                                             #
#   Author:  Bishal G. Tamang                                                 #
#                                                                             #
###############################################################################


# =============================================================================
# 1. SETUP: Locate project root and source dependencies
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

# Shared functions of the growth-stage window models
source(file.path(PROJECT_ROOT, "04_growth_stage_windows",
                 "04_shared_functions.R"))

# Load required packages
load_packages(verbose = FALSE, exclude_groups = "spatial")


# =============================================================================
# 2. PARSE ARGUMENTS
# =============================================================================

parse_window_args <- function() {
  # Priority: command-line args > environment variables > SLURM array task ID

  args <- commandArgs(trailingOnly = TRUE)

  # Parse named args
  dataset      <- NULL
  target       <- NULL
  growth_stage <- NULL

  i <- 1L
  while (i <= length(args)) {
    if (args[i] %in% c("--dataset", "-d") && i < length(args)) {
      dataset <- args[i + 1L]; i <- i + 2L
    } else if (args[i] %in% c("--target", "-t") && i < length(args)) {
      target <- args[i + 1L]; i <- i + 2L
    } else if (args[i] %in% c("--growth_stage", "-gs") && i < length(args)) {
      growth_stage <- args[i + 1L]; i <- i + 2L
    } else {
      i <- i + 1L
    }
  }

  # Fall back to environment variables
  if (is.null(dataset))      dataset      <- Sys.getenv("DATASET",      unset = "")
  if (is.null(target))       target       <- Sys.getenv("TARGET",       unset = "")
  if (is.null(growth_stage)) growth_stage <- Sys.getenv("GROWTH_STAGE", unset = "")

  # Fall back to SLURM array task ID if any argument is still missing
  task_id <- get_task_id()
  if (task_id > 0L && (nchar(dataset) == 0L || nchar(target) == 0L ||
                       nchar(growth_stage) == 0L)) {
    # Build parameter grid
    param_grid <- expand.grid(
      dataset      = c("SF_UAV", "EF_UAV", "SF_SATELLITE", "EF_SATELLITE"),
      growth_stage = c("Vegetative", "Reproductive", "Maturity"),
      target       = c("yield", "peak_lai"),
      stringsAsFactors = FALSE
    )
    task_params <- get_task_params(task_id, param_grid)
    if (nchar(dataset) == 0L)      dataset      <- task_params$dataset
    if (nchar(target) == 0L)       target       <- task_params$target
    if (nchar(growth_stage) == 0L) growth_stage <- task_params$growth_stage
  }

  # Validate
  if (nchar(dataset) == 0L) {
    stop("DATASET not specified. Use --dataset, DATASET env var, or ",
         "SLURM array task.", call. = FALSE)
  }
  if (nchar(target) == 0L) {
    stop("TARGET not specified. Use --target, TARGET env var, or ",
         "SLURM array task.", call. = FALSE)
  }
  if (nchar(growth_stage) == 0L) {
    stop("GROWTH_STAGE not specified. Use --growth_stage, GROWTH_STAGE env var, ",
         "or SLURM array task.", call. = FALSE)
  }

  # Validate dataset
  valid_datasets <- c("SF_UAV", "EF_UAV", "SF_SATELLITE", "EF_SATELLITE")
  if (!dataset %in% valid_datasets) {
    stop("Invalid DATASET '", dataset, "'. Must be one of: ",
         paste(valid_datasets, collapse = ", "), call. = FALSE)
  }

  # Validate target
  valid_targets <- c("yield", "peak_lai")
  if (!target %in% valid_targets) {
    stop("Invalid TARGET '", target, "'. Must be one of: ",
         paste(valid_targets, collapse = ", "), call. = FALSE)
  }

  # Validate growth stage
  valid_stages <- c("Vegetative", "Reproductive", "Maturity")
  if (!growth_stage %in% valid_stages) {
    stop("Invalid GROWTH_STAGE '", growth_stage, "'. Must be one of: ",
         paste(valid_stages, collapse = ", "), call. = FALSE)
  }

  list(dataset = dataset, target = target, growth_stage = growth_stage)
}

params       <- parse_window_args()
DATASET      <- params$dataset
TARGET       <- params$target
GROWTH_STAGE <- params$growth_stage

log_msg(paste0("Growth-stage window models | DATASET=", DATASET,
                " | TARGET=", TARGET, " | GROWTH_STAGE=", GROWTH_STAGE))


# =============================================================================
# 3. LOAD DATA
# =============================================================================

data_file <- file.path(CONFIG$paths$data_processed,
                        paste0(DATASET, "_harmonized.csv"))
data <- load_dataset(data_file, name = paste0(DATASET, " harmonized"))

# Validate required columns
validate_data_structure(data,
  required_cols = c("Plot_ID", "Spacing", "Leaf_type", "DAP", TARGET),
  name = DATASET
)


# =============================================================================
# 4. ASSIGN GROWTH STAGES
# =============================================================================
# Growth stage boundaries are read from CONFIG$data$growth_stages.

# If Growth_Stage column does not already exist, assign from DAP
if (!"Growth_Stage" %in% colnames(data)) {
  log_msg("Growth_Stage column not found. Assigning from DAP using config.")
  data <- get_growth_stage_timepoints(data, CONFIG)
} else {
  log_msg("Growth_Stage column already present in data.")
  stage_table <- table(data$Growth_Stage)
  log_msg(paste0("  Existing stage counts: ",
                  paste(names(stage_table), "=", as.integer(stage_table),
                        collapse = ", ")))
}

# Check we have data for the requested growth stage
n_stage_rows <- sum(data$Growth_Stage == GROWTH_STAGE, na.rm = TRUE)
if (n_stage_rows == 0L) {
  stop("No observations found for Growth_Stage == '", GROWTH_STAGE,
       "'. Available stages: ",
       paste(unique(data$Growth_Stage[!is.na(data$Growth_Stage)]),
             collapse = ", "),
       call. = FALSE)
}
log_msg(paste0("Rows for stage '", GROWTH_STAGE, "': ", n_stage_rows))


# =============================================================================
# 5. PREPARE GROWTH-STAGE AGGREGATED DATA
# =============================================================================

log_msg(paste0("Aggregating features within growth stage: ", GROWTH_STAGE))

feature_cols <- identify_feature_cols(data, CONFIG)

data_gs <- tryCatch(
  prepare_growth_stage_data(
    data         = data,
    feature_cols = feature_cols,
    growth_stage = GROWTH_STAGE,
    target_var   = TARGET,
    config       = CONFIG
  ),
  error = function(e) {
    stop("Growth stage data preparation failed: ", conditionMessage(e),
         call. = FALSE)
  }
)

log_msg(paste0("Growth-stage data: ", nrow(data_gs), " plots x ",
                ncol(data_gs), " columns."))

# Check minimum plots
if (nrow(data_gs) < 10L) {
  stop("Only ", nrow(data_gs), " plots available after growth stage ",
       "aggregation. Minimum 10 required.", call. = FALSE)
}


# =============================================================================
# 6. BUILD TARGET INFO
# =============================================================================

target_info <- list(
  label = TARGET,
  type  = if (TARGET == "yield") "yield"
          else if (TARGET == "peak_lai") "lai"
          else "unknown"
)


# =============================================================================
# 7. RUN MODELING PIPELINE
# =============================================================================

output_dir <- CONFIG$paths$outputs_growth_stage_windows
ensure_dir(output_dir)

log_dir <- CONFIG$paths$outputs_logs
ensure_dir(log_dir)

init_session(CONFIG, log_dir = log_dir)

ds_name  <- paste0(DATASET, "_", GROWTH_STAGE)
log_file <- file.path(log_dir,
                       paste0("growth_stage_windows_", ds_name, "_", TARGET, ".log"))

total_start <- proc.time()

results <- tryCatch(
  run_growth_stage_pipeline(
    data         = data_gs,
    dataset_name = ds_name,
    growth_stage = GROWTH_STAGE,
    target_var   = TARGET,
    config       = CONFIG,
    log_file     = log_file
  ),
  error = function(e) {
    stop("Modeling pipeline failed: ", conditionMessage(e), call. = FALSE)
  }
)


# =============================================================================
# 8. SAVE RESULTS
# =============================================================================

task_id <- Sys.getenv("SLURM_ARRAY_TASK_ID", unset = "local")
save_window_results(results, output_dir, DATASET, GROWTH_STAGE, task_id)

total_elapsed <- (proc.time() - total_start)["elapsed"]
log_msg(paste0("=== Growth-stage window models COMPLETE === ",
                DATASET, " | ", GROWTH_STAGE, " | ", TARGET, " | ",
                format_duration(total_elapsed)))


###############################################################################
# END OF 04a_growth_stage_modeling.R
###############################################################################
