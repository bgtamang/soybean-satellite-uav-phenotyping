###############################################################################
# utils_common.R
# Soybean Remote Sensing Pipeline - General-purpose utilities
#
# Description:
#   Common utility functions used by every script in the pipeline.
#   Provides logging, directory management, session tracking, seeds,
#   checkpointing, sourcing of the utility files, duration formatting, and
#   error handling.
#
# Usage:
#   source("R/utils_common.R")
#
###############################################################################


#' Log a timestamped message to console and optionally to a file
#'
#' @param msg Character. The message to log.
#' @param level Character. Log level: "INFO", "WARN", "ERROR", "DEBUG".
#'   Default is "INFO".
#' @param log_file Character or NULL. If provided, the message is also appended
#'   to this file path.
#' @return Invisible NULL.
log_msg <- function(msg, level = "INFO", log_file = NULL) {
  if (!is.character(msg) || length(msg) == 0) {
    msg <- as.character(msg)
  }
  level <- match.arg(level, c("INFO", "WARN", "ERROR", "DEBUG"))

  timestamp <- format(Sys.time(), "%Y-%m-%d %H:%M:%S")
  formatted <- paste0("[", timestamp, "] [", level, "] ", msg)

  message(formatted)

  if (!is.null(log_file)) {
    if (!is.character(log_file) || nchar(log_file) == 0) {
      warning("log_msg: log_file must be a non-empty character string. Skipping file write.")
    } else {
      tryCatch({
        parent_dir <- dirname(log_file)
        if (!dir.exists(parent_dir)) {
          dir.create(parent_dir, recursive = TRUE, showWarnings = FALSE)
        }
        cat(formatted, "\n", file = log_file, append = TRUE)
      }, error = function(e) {
        warning(paste0("log_msg: Failed to write to log file '", log_file,
                        "': ", e$message))
      })
    }
  }

  invisible(NULL)
}


#' Create a directory recursively if it does not already exist
#'
#' @param path Character. The directory path to ensure exists.
#' @return The path, returned invisibly.
ensure_dir <- function(path) {
  if (!is.character(path) || length(path) != 1 || nchar(path) == 0) {
    stop("ensure_dir: 'path' must be a single non-empty character string.")
  }

  if (!dir.exists(path)) {
    dir.create(path, recursive = TRUE, showWarnings = FALSE)
    log_msg(paste0("Created directory: ", path))
  }

  invisible(path)
}


#' Initialize a pipeline session and record environment information
#'
#' Records R version, platform, loaded package versions, and a timestamp.
#' Optionally writes the information to a session_info.txt file.
#'
#' @param config List. The pipeline configuration object.
#' @param log_dir Character or NULL. If provided, session info is written to
#'   file.path(log_dir, "session_info.txt").
#' @return A named list containing session information.
init_session <- function(config, log_dir = NULL) {
  if (!is.list(config)) {
    stop("init_session: 'config' must be a list.")
  }

  r_version <- paste0(R.version$major, ".", R.version$minor)
  platform <- R.version$platform
  timestamp <- format(Sys.time(), "%Y-%m-%d %H:%M:%S")

  # Collect loaded package versions
  loaded_pkgs <- loadedNamespaces()
  pkg_versions <- vapply(loaded_pkgs, function(pkg) {
    tryCatch(as.character(packageVersion(pkg)), error = function(e) "unknown")
  }, character(1))
  names(pkg_versions) <- loaded_pkgs

  session_info <- list(
    r_version  = r_version,
    platform   = platform,
    timestamp  = timestamp,
    packages   = pkg_versions
  )

  log_msg(paste0("Session initialized: R ", r_version, " on ", platform))


  if (!is.null(log_dir)) {
    ensure_dir(log_dir)
    info_file <- file.path(log_dir, "session_info.txt")

    lines <- c(
      paste0("Session Info - ", timestamp),
      paste0("R Version: ", r_version),
      paste0("Platform:  ", platform),
      "",
      "Loaded Packages:",
      paste0("  ", names(pkg_versions), " = ", pkg_versions)
    )

    tryCatch({
      writeLines(lines, info_file)
      log_msg(paste0("Session info written to: ", info_file))
    }, error = function(e) {
      log_msg(paste0("Failed to write session info: ", e$message), level = "WARN")
    })
  }

  invisible(session_info)
}


#' Get the reproducible seed for a given repetition
#'
#' A simple wrapper around the seed function stored in config for clarity.
#'
#' @param rep Integer. The repetition number.
#' @param config List. The pipeline configuration object. Must contain
#'   config$reproducibility$rep_seed_fn, a function that takes an integer
#'   and returns an integer seed.
#' @return Integer. The seed for the given repetition.
get_rep_seed <- function(rep, config) {
  if (!is.numeric(rep) || length(rep) != 1) {
    stop("get_rep_seed: 'rep' must be a single numeric value.")
  }
  if (is.null(config$reproducibility$rep_seed_fn)) {
    stop("get_rep_seed: config$reproducibility$rep_seed_fn is not defined.")
  }
  if (!is.function(config$reproducibility$rep_seed_fn)) {
    stop("get_rep_seed: config$reproducibility$rep_seed_fn must be a function.")
  }

  config$reproducibility$rep_seed_fn(as.integer(rep))
}


#' Save an R object as an RDS checkpoint with metadata
#'
#' Wraps the object with a timestamp and label, then writes to disk via
#' saveRDS.
#'
#' @param obj Any R object to save.
#' @param path Character. The file path for the .rds output.
#' @param label Character. A descriptive label for the checkpoint.
#'   Default is "checkpoint".
#' @return Invisible NULL.
save_checkpoint <- function(obj, path, label = "checkpoint") {
  if (!is.character(path) || length(path) != 1 || nchar(path) == 0) {
    stop("save_checkpoint: 'path' must be a single non-empty character string.")
  }

  ensure_dir(dirname(path))

  checkpoint <- list(
    data      = obj,
    timestamp = Sys.time(),
    label     = label
  )

  saveRDS(checkpoint, file = path)
  log_msg(paste0("Checkpoint saved [", label, "]: ", path))

  invisible(NULL)
}


#' Source all utility files in dependency order
#'
#' Sources all R/utils_*.R files from the project root. Files are sourced
#' in a fixed order to respect dependencies: utils_common.R first, then
#' utils_data.R, utils_slurm.R, and finally any remaining utils files
#' alphabetically.
#'
#' @param project_root Character. The project root directory path.
#' @return Invisible NULL.
source_utilities <- function(project_root) {
  if (!is.character(project_root) || length(project_root) != 1) {
    stop("source_utilities: 'project_root' must be a single character string.")
  }

  r_dir <- file.path(project_root, "R")
  if (!dir.exists(r_dir)) {
    stop(paste0("source_utilities: R directory not found at '", r_dir, "'."))
  }

  all_utils <- list.files(r_dir, pattern = "^utils_.*\\.R$", full.names = TRUE)
  if (length(all_utils) == 0) {
    log_msg("No utility files found to source.", level = "WARN")
    return(invisible(NULL))
  }

  # Define priority order
  priority_basenames <- c("utils_common.R", "utils_data.R", "utils_slurm.R")
  priority_files <- file.path(r_dir, priority_basenames)
  priority_files <- priority_files[file.exists(priority_files)]

  # Remaining files alphabetically
  remaining <- setdiff(all_utils, priority_files)
  remaining <- sort(remaining)

  ordered_files <- c(priority_files, remaining)

  for (f in ordered_files) {
    tryCatch({
      source(f, local = FALSE)
      log_msg(paste0("Sourced: ", basename(f)))
    }, error = function(e) {
      log_msg(paste0("Failed to source ", basename(f), ": ", e$message),
              level = "ERROR")
    })
  }

  invisible(NULL)
}


#' Format a duration in seconds into a human-readable string
#'
#' @param seconds Numeric. Duration in seconds.
#' @return Character. Formatted as "Xh Ym Zs" (omitting zero components
#'   except seconds, which is always shown).
format_duration <- function(seconds) {
  if (!is.numeric(seconds) || length(seconds) != 1 || seconds < 0) {
    stop("format_duration: 'seconds' must be a single non-negative number.")
  }

  seconds <- round(seconds)
  h <- seconds %/% 3600
  m <- (seconds %% 3600) %/% 60
  s <- seconds %% 60

  parts <- character(0)
  if (h > 0) parts <- c(parts, paste0(h, "h"))
  if (m > 0 || h > 0) parts <- c(parts, paste0(m, "m"))
  parts <- c(parts, paste0(s, "s"))

  paste(parts, collapse = " ")
}


#' Execute an expression with error logging (never silently fails)
#'
#' Wraps an expression in tryCatch. On error, logs the full error message
#' and optional context, then returns NULL. Errors are never silently
#' swallowed.
#'
#' @param expr An R expression to evaluate.
#' @param context Character. Additional context to include in the error log
#'   message. Default is "".
#' @param log_file Character or NULL. If provided, error messages are also
#'   written to this log file.
#' @return The result of evaluating expr, or NULL if an error occurred.
safe_tryCatch <- function(expr, context = "", log_file = NULL) {
  tryCatch(
    expr,
    error = function(e) {
      context_str <- if (nchar(context) > 0) {
        paste0(" [Context: ", context, "]")
      } else {
        ""
      }
      error_msg <- paste0("Error", context_str, ": ", conditionMessage(e))
      log_msg(error_msg, level = "ERROR", log_file = log_file)
      return(NULL)
    }
  )
}
