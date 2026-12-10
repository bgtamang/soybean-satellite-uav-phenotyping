###############################################################################
#                                                                             #
#   07_run_site_transfer.R                                                    #
#   Site-transfer models: run script                                          #
#                                                                             #
#   Runs the transfer experiments between the two sites: direct transfer      #
#   and retraining with part of the receiving site's plots.                   #
#                                                                             #
#   Author:  Bishal G. Tamang                                                 #
###############################################################################


# =============================================================================
# 0. RESOLVE PROJECT ROOT AND SOURCE CONFIG
# =============================================================================

# Determine the directory containing this script
this_script_dir <- tryCatch({
  script_path <- sys.frame(1)$ofile
  if (!is.null(script_path)) {
    normalizePath(dirname(script_path), winslash = "/")
  } else {
    NULL
  }
}, error = function(e) NULL)

# Fallback: commandArgs for Rscript invocation
if (is.null(this_script_dir)) {
  args <- commandArgs(trailingOnly = FALSE)
  file_arg <- grep("^--file=", args, value = TRUE)
  if (length(file_arg) > 0) {
    this_script_dir <- normalizePath(
      dirname(sub("^--file=", "", file_arg[1])),
      winslash = "/"
    )
  }
}

# Final fallback: working directory
if (is.null(this_script_dir)) {
  this_script_dir <- getwd()
}

# Project root is one level up from 07_site_transfer/
project_root <- normalizePath(file.path(this_script_dir, ".."),
                              winslash = "/", mustWork = FALSE)

# Source config and packages
source(file.path(project_root, "config", "packages.R"))
config_path <- file.path(project_root, "config", "config.R")
if (!file.exists(config_path)) {
  stop("Cannot find config/config.R at: ", config_path,
       "\nProject root resolved to: ", project_root, call. = FALSE)
}
source(config_path)
if (nchar(Sys.getenv("SLURM_JOB_ID", unset = "")) > 0L) {
  source(file.path(project_root, "config", "config_hpc.R"))
}

# Source utilities (must source utils_common.R first to define source_utilities)
source(file.path(project_root, "R", "utils_common.R"))
source_utilities(project_root)

# Load packages (excluding spatial packages not needed on HPC)
load_packages(verbose = FALSE, exclude_groups = "spatial")


# =============================================================================
# 1. PIPELINE SETUP
# =============================================================================

# The site-transfer models use the models in CONFIG$transfer$model_names
# (LASSO, ridge, random forest, SVM).  They replace the global model_names,
# so train_all_models() and all result-reading code pick them up.
if (!is.null(CONFIG$transfer$model_names)) {
  CONFIG$models$model_names <- CONFIG$transfer$model_names
}

log_msg(strrep("=", 78))
log_msg("  SITE TRANSFER: TRANSFER OF MODELS BETWEEN THE SITES")
log_msg(strrep("=", 78))
log_msg(paste0("Project root: ", project_root))
log_msg(paste0("Started: ", format(Sys.time(), "%Y-%m-%d %H:%M:%S")))

# Overall log file
master_log <- file.path(CONFIG$paths$outputs_logs,
                        paste0("07_run_site_transfer_",
                               format(Sys.time(), "%Y%m%d_%H%M%S"), ".log"))
ensure_dir(dirname(master_log))

# Record session info
init_session(CONFIG, log_dir = CONFIG$paths$outputs_logs)

# Ensure all output directories exist
ensure_dir(CONFIG$paths$outputs_site_transfer)

overall_t0 <- proc.time()


# =============================================================================
# 2. TRANSFER BETWEEN THE SITES (direct + retraining + target-only)
# =============================================================================
# NOTE: Target-only control is NOT run as a separate step because
#       07a_site_transfer.R already runs target_only_training() alongside
#       cross_site_pooling() at every proportion using the same seed.

log_msg("\n", log_file = master_log)
log_msg(strrep("-", 78), log_file = master_log)
log_msg("Transfer between the sites (SF <-> EF)", log_file = master_log)
log_msg(strrep("-", 78), log_file = master_log)

step1_script <- file.path(this_script_dir, "07a_site_transfer.R")

step1_t0 <- proc.time()
step1_ok <- tryCatch({
  source(step1_script, local = new.env(parent = globalenv()))
  TRUE
}, error = function(e) {
  log_msg(paste0("Transfer between the sites FAILED: ", conditionMessage(e)),
          level = "ERROR", log_file = master_log)
  FALSE
})
step1_elapsed <- (proc.time() - step1_t0)["elapsed"]

log_msg(paste0("Transfer between the sites ", if (step1_ok) "COMPLETED" else "FAILED",
                " in ", format_duration(step1_elapsed)),
        log_file = master_log)


# =============================================================================
# 3. SUMMARY
# =============================================================================

overall_elapsed <- (proc.time() - overall_t0)["elapsed"]

log_msg("\n", log_file = master_log)
log_msg(strrep("=", 78), log_file = master_log)
log_msg("  SITE TRANSFER SUMMARY", log_file = master_log)
log_msg(strrep("=", 78), log_file = master_log)

steps <- data.frame(
  step = "Transfer between the sites",
  status = if (step1_ok) "OK" else "FAIL",
  elapsed = format_duration(step1_elapsed),
  stringsAsFactors = FALSE
)

for (i in seq_len(nrow(steps))) {
  log_msg(paste0("  [", steps$status[i], "] ",
                  steps$step[i], " -- ", steps$elapsed[i]),
          log_file = master_log)
}

n_ok   <- sum(steps$status == "OK")
n_fail <- sum(steps$status == "FAIL")

log_msg(paste0("\n  Total: ", n_ok, "/1 steps succeeded, ",
                n_fail, "/1 failed"),
        log_file = master_log)
log_msg(paste0("  Total elapsed time: ", format_duration(overall_elapsed)),
        log_file = master_log)
log_msg(paste0("  Finished: ", format(Sys.time(), "%Y-%m-%d %H:%M:%S")),
        log_file = master_log)
log_msg(paste0("  Log: ", master_log), log_file = master_log)

log_msg(strrep("=", 78), log_file = master_log)

# Exit with non-zero status if any step failed (for SLURM error detection)
if (n_fail > 0 && !interactive()) {
  quit(status = 1, save = "no")
}


###############################################################################
# END OF 07_run_site_transfer.R
###############################################################################
