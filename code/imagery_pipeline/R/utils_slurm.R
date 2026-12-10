###############################################################################
# utils_slurm.R
# Soybean Remote Sensing Pipeline - SLURM helpers
#
# Description:
#   Functions that detect the runtime environment (SLURM cluster or local
#   Linux/Windows), read the SLURM array task ID, and map a task ID to a row
#   of a parameter grid.
#
# Dependencies:
#   - R/utils_common.R (log_msg)
#
# Usage:
#   source("R/utils_common.R")
#   source("R/utils_slurm.R")
#
###############################################################################


#' Detect the current runtime environment
#'
#' Checks for the SLURM_JOB_ID environment variable to determine if the
#' session is running on a SLURM cluster. Otherwise, inspects the OS
#' platform to classify the environment as local Linux or local Windows.
#'
#' @return Character. One of "slurm", "local_linux", or "local_windows".
detect_environment <- function() {
  slurm_job_id <- Sys.getenv("SLURM_JOB_ID", unset = "")

  if (nchar(slurm_job_id) > 0) {
    env <- "slurm"
  } else if (.Platform$OS.type == "unix") {
    env <- "local_linux"
  } else {
    env <- "local_windows"
  }

  log_msg(paste0("Detected environment: ", env))
  env
}


#' Get the SLURM array task ID
#'
#' Returns the SLURM_ARRAY_TASK_ID environment variable as an integer.
#' If not running under a SLURM array job, returns 0.
#'
#' @return Integer. The task ID (1-indexed on SLURM), or 0 if local.
get_task_id <- function() {
  task_id_str <- Sys.getenv("SLURM_ARRAY_TASK_ID", unset = "")

  if (nchar(task_id_str) == 0) {
    log_msg("Not a SLURM array job. Returning task_id = 0.")
    return(0L)
  }

  task_id <- as.integer(task_id_str)
  if (is.na(task_id)) {
    log_msg(paste0("Invalid SLURM_ARRAY_TASK_ID: '", task_id_str,
                    "'. Returning 0."), level = "WARN")
    return(0L)
  }

  log_msg(paste0("SLURM array task ID: ", task_id))
  task_id
}


#' Map a SLURM array task ID to a row in a parameter grid
#'
#' For array jobs, each task processes a different combination of
#' parameters (e.g., dataset, timepoint, model type). This function
#' returns the row of the parameter grid that corresponds to the given
#' task ID.
#'
#' @param task_id Integer. The SLURM array task ID (1-indexed).
#' @param param_grid A data.frame. Each row is one parameter combination.
#' @return A single-row data.frame (the row corresponding to task_id).
#' @details The task_id is used as a 1-based row index. If task_id is 0
#'   (local execution), the first row is returned with a warning.
get_task_params <- function(task_id, param_grid) {
  if (!is.numeric(task_id) || length(task_id) != 1) {
    stop("get_task_params: 'task_id' must be a single integer.")
  }
  if (!is.data.frame(param_grid) || nrow(param_grid) == 0) {
    stop("get_task_params: 'param_grid' must be a non-empty data.frame.")
  }

  task_id <- as.integer(task_id)

  if (task_id == 0L) {
    log_msg("Task ID is 0 (local mode). Using first row of param_grid.",
            level = "WARN")
    task_id <- 1L
  }

  if (task_id < 1 || task_id > nrow(param_grid)) {
    stop(paste0("get_task_params: task_id ", task_id,
                " is out of range. param_grid has ", nrow(param_grid),
                " rows (valid range: 1-", nrow(param_grid), ")."))
  }

  params <- param_grid[task_id, , drop = FALSE]

  log_msg(paste0("Task ", task_id, " parameters: ",
                  paste(colnames(params), "=", params[1, ], collapse = ", ")))

  params
}
