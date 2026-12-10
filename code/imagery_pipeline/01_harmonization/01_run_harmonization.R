###############################################################################
#                                                                             #
#   01_run_harmonization.R                                                    #
#   Soybean Remote Sensing Pipeline -- Harmonization: run script              #
#                                                                             #
#   Purpose:                                                                  #
#     Runs the data harmonization step: sources the configuration and         #
#     utility files, then runs the sub-scripts 01a through 01f in sequence    #
#     and writes cleaned, validated, harmonized datasets for modeling.        #
#                                                                             #
#   Usage:                                                                    #
#     From project root:                                                      #
#       Rscript 01_harmonization/01_run_harmonization.R                       #
#     Or in RStudio:                                                          #
#       source("01_harmonization/01_run_harmonization.R")                     #
#                                                                             #
#   Outputs:                                                                  #
#     - data/processed/SF_UAV_harmonized.csv                                  #
#     - data/processed/SF_SATELLITE_harmonized.csv                            #
#     - data/processed/EF_UAV_harmonized.csv                                  #
#     - data/processed/EF_SATELLITE_harmonized.csv                            #
#     - data/processed/SF_COMBINED_harmonized.csv                             #
#     - data/processed/EF_COMBINED_harmonized.csv                             #
#     - data/processed/LAI_DAP_reference.csv                                  #
#     - data/processed/data_dictionary.csv                                    #
#     - data/processed/cleaning_log.txt                                       #
#     - outputs/logs/session_info.txt                                         #
#                                                                             #
#   Dependencies:                                                             #
#     - config/config.R                                                       #
#     - R/utils_common.R                                                      #
#     - R/utils_data.R                                                        #
#     - Packages: dplyr, readr, readxl, stringr                               #
#                                                                             #
#   Author:  Bishal G. Tamang                                                 #
#                                                                             #
###############################################################################

cat("\n")
cat("###############################################################################\n")
cat("#                                                                             #\n")
cat("#   Soybean Remote Sensing Pipeline                                        #\n")
cat("#   Stage 01: Data Harmonization                                              #\n")
cat("#                                                                             #\n")
cat("###############################################################################\n")
cat("\n")

pipeline_start <- Sys.time()


# =============================================================================
# 1. SET PROJECT ROOT
# =============================================================================
# Determine the project root dynamically. This script lives at
# {PROJECT_ROOT}/01_harmonization/01_run_harmonization.R, so the project
# root is one level up.

# Try to determine from the script's own location
.get_script_dir <- function() {
  # Method 1: Rscript --file=...
  args <- commandArgs(trailingOnly = FALSE)
  file_arg <- grep("^--file=", args, value = TRUE)
  if (length(file_arg) > 0) {
    return(normalizePath(dirname(sub("^--file=", "", file_arg[1])),
                          winslash = "/"))
  }
  # Method 2: source() from RStudio / interactive session
  if (sys.nframe() > 0) {
    for (i in rev(seq_len(sys.nframe()))) {
      env <- sys.frame(i)
      if (!is.null(env$ofile)) {
        return(normalizePath(dirname(env$ofile), winslash = "/"))
      }
    }
  }
  # Fallback
  return(NULL)
}

script_dir <- .get_script_dir()

if (!is.null(script_dir)) {
  PROJECT_ROOT <- normalizePath(file.path(script_dir, ".."),
                                 winslash = "/", mustWork = FALSE)
} else {
  # Fallback: assume working directory is the project root, or check common
  # locations
  candidates <- c(
    getwd(),
    normalizePath(file.path(getwd(), ".."), winslash = "/", mustWork = FALSE),
    file.path(getwd(), "code", "imagery_pipeline")
  )
  PROJECT_ROOT <- NULL
  for (cand in candidates) {
    if (file.exists(file.path(cand, "config", "config.R"))) {
      PROJECT_ROOT <- normalizePath(cand, winslash = "/", mustWork = FALSE)
      break
    }
  }
  if (is.null(PROJECT_ROOT)) {
    stop("Cannot determine PROJECT_ROOT. Please run from the project root ",
         "or set working directory appropriately.", call. = FALSE)
  }
}

cat(paste0("[INIT] Project root: ", PROJECT_ROOT, "\n"))


# =============================================================================
# 2. SOURCE CONFIGURATION
# =============================================================================

config_file <- file.path(PROJECT_ROOT, "config", "config.R")
if (!file.exists(config_file)) {
  stop("Configuration file not found: ", config_file, call. = FALSE)
}
source(config_file)
cat("[INIT] Configuration loaded\n")


# =============================================================================
# 3. SOURCE UTILITY FILES
# =============================================================================

utils_common_file <- file.path(PROJECT_ROOT, "R", "utils_common.R")
utils_data_file   <- file.path(PROJECT_ROOT, "R", "utils_data.R")

if (!file.exists(utils_common_file)) {
  stop("Utility file not found: ", utils_common_file, call. = FALSE)
}
if (!file.exists(utils_data_file)) {
  stop("Utility file not found: ", utils_data_file, call. = FALSE)
}

source(utils_common_file)
source(utils_data_file)
log_msg("Utility files sourced: utils_common.R, utils_data.R")


# =============================================================================
# 4. INITIALIZE SESSION LOGGING
# =============================================================================

log_dir <- CONFIG$paths$outputs_logs
ensure_dir(log_dir)

session_info <- init_session(CONFIG, log_dir = log_dir)

# Create a harmonization-specific log file
harmonization_log <- file.path(log_dir,
  paste0("harmonization_", format(Sys.time(), "%Y%m%d_%H%M%S"), ".log"))

log_msg(paste0("Harmonization log: ", harmonization_log))
log_msg(paste0("R version: ", session_info$r_version,
                " on ", session_info$platform))


# =============================================================================
# 5. RUN HARMONIZATION SUB-SCRIPTS IN ORDER
# =============================================================================

harmonization_dir <- file.path(PROJECT_ROOT, "01_harmonization")

sub_scripts <- c(
  "01a_load_and_validate.R",
  "01b_temporal_mapping.R",
  "01c_feature_cleaning.R",
  "01d_growth_stage_assign.R",
  "01e_output_harmonized.R",
  "01f_create_combined.R"
)

for (script_name in sub_scripts) {
  script_path <- file.path(harmonization_dir, script_name)

  if (!file.exists(script_path)) {
    log_msg(paste0("ERROR: Sub-script not found: ", script_path), level = "ERROR")
    stop("Missing harmonization sub-script: ", script_name, call. = FALSE)
  }

  log_msg(paste0("--- Running: ", script_name, " ---"))

  tryCatch({
    source(script_path, local = FALSE)
  }, error = function(e) {
    log_msg(paste0("FATAL ERROR in ", script_name, ": ", e$message),
            level = "ERROR")
    # Write partial cleaning log before aborting
    if (exists("CLEANING_LOG") && length(CLEANING_LOG) > 0) {
      partial_log_file <- file.path(CONFIG$paths$data_processed,
                                     "cleaning_log_PARTIAL.txt")
      tryCatch({
        ensure_dir(dirname(partial_log_file))
        writeLines(
          c(paste0("PARTIAL LOG -- Error in ", script_name),
            paste0("Error: ", e$message),
            "",
            CLEANING_LOG),
          partial_log_file
        )
        log_msg(paste0("Partial cleaning log written to: ", partial_log_file),
                level = "WARN")
      }, error = function(e2) NULL)
    }
    stop("Harmonization aborted due to error in ", script_name, ": ",
         e$message, call. = FALSE)
  })

  log_msg(paste0("--- Completed: ", script_name, " ---"))
}


# =============================================================================
# 6. COMPLETION SUMMARY
# =============================================================================

pipeline_end <- Sys.time()
total_elapsed <- as.numeric(difftime(pipeline_end, pipeline_start, units = "secs"))

cat("\n")
log_msg("###############################################################")
log_msg("#   HARMONIZATION COMPLETE                                    #")
log_msg("###############################################################")
log_msg("")

# Dataset dimensions summary
if (exists("HARMONIZE_ENV") && !is.null(HARMONIZE_ENV$dataset_dims)) {
  log_msg("Final harmonized dataset dimensions:")
  for (ds_name in names(HARMONIZE_ENV$dataset_dims)) {
    dims <- HARMONIZE_ENV$dataset_dims[[ds_name]]
    log_msg(paste0("  ", ds_name, ": ",
                    dims["rows"], " rows x ", dims["cols"], " cols"))
  }
  total_rows <- sum(vapply(HARMONIZE_ENV$dataset_dims,
                            function(d) d["rows"], numeric(1)))
  log_msg(paste0("  TOTAL: ", total_rows, " observations"))
}

log_msg("")
log_msg(paste0("Output directory: ", CONFIG$paths$data_processed))
log_msg(paste0("Total runtime: ", format_duration(total_elapsed)))
log_msg("")

cat("\n")
cat("###############################################################################\n")
cat("#   Harmonization stage finished successfully.                                #\n")
cat(paste0("#   Runtime: ", format_duration(total_elapsed),
           paste(rep(" ", max(1, 63 - nchar(format_duration(total_elapsed)))),
                 collapse = ""), "#\n"))
cat("#   Output: data/processed/                                                   #\n")
cat("###############################################################################\n")
cat("\n")

###############################################################################
# END OF 01_run_harmonization.R
###############################################################################
