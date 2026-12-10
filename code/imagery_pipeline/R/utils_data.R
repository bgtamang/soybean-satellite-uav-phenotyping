###############################################################################
# utils_data.R
# Soybean Remote Sensing Pipeline - Data loading and feature identification
#
# Description:
#   Functions for loading CSV datasets, identifying the feature columns
#   (all non-metadata columns), removing the donor-parent checks, and
#   validating the data structure and the per-plot targets.
#
# Dependencies:
#   - R/utils_common.R (log_msg)
#
# Usage:
#   source("R/utils_common.R")
#   source("R/utils_data.R")
#
###############################################################################


#' Load a CSV dataset with validation
#'
#' Reads a CSV file into a data.frame. Validates that the file exists and
#' that the resulting data.frame has at least one row. Logs the dimensions
#' on success.
#'
#' @param file_path Character. Path to the CSV file.
#' @param name Character. A descriptive name for the dataset, used in log
#'   messages. Default is "dataset".
#' @return A data.frame.
#' @details Stops with an informative error if the file does not exist or
#'   contains no rows.
load_dataset <- function(file_path, name = "dataset") {
  if (!is.character(file_path) || length(file_path) != 1 || nchar(file_path) == 0) {
    stop("load_dataset: 'file_path' must be a single non-empty character string.")
  }

  if (!file.exists(file_path)) {
    stop(paste0("load_dataset: File not found: '", file_path,
                "'. Cannot load ", name, "."))
  }

  data <- tryCatch(
    utils::read.csv(file_path, stringsAsFactors = FALSE),
    error = function(e) {
      stop(paste0("load_dataset: Failed to read '", file_path, "': ", e$message))
    }
  )

  if (nrow(data) == 0) {
    stop(paste0("load_dataset: '", name, "' loaded from '", file_path,
                "' has 0 rows."))
  }

  log_msg(paste0("Loaded ", name, ": ", nrow(data), " rows x ", ncol(data),
                  " cols from ", basename(file_path)))

  data
}


#' Identify feature columns (non-metadata)
#'
#' Returns all column names from a data.frame that are NOT listed in
#' config$data$metadata_cols. These are assumed to be the spectral band
#' and vegetation index features.
#'
#' @param data A data.frame.
#' @param config List. Pipeline configuration. Must contain
#'   config$data$metadata_cols (character vector).
#' @return Character vector of feature column names.
identify_feature_cols <- function(data, config) {
  if (!is.data.frame(data)) {
    stop("identify_feature_cols: 'data' must be a data.frame.")
  }
  if (is.null(config$data$metadata_cols)) {
    stop("identify_feature_cols: config$data$metadata_cols is not defined.")
  }

  metadata_cols <- config$data$metadata_cols
  feature_cols <- setdiff(colnames(data), metadata_cols)

  if (length(feature_cols) == 0) {
    log_msg("No feature columns identified. All columns are metadata.",
            level = "WARN")
  } else {
    log_msg(paste0("Identified ", length(feature_cols), " feature columns (",
                    length(metadata_cols), " metadata columns excluded)."))
  }

  feature_cols
}


#' Validate that required columns are present in a data.frame
#'
#' Checks that all required column names exist in the data.frame. If any
#' are missing, stops with an informative error listing the missing columns.
#'
#' @param data A data.frame.
#' @param required_cols Character vector. Column names that must be present.
#' @param name Character. A descriptive name for the dataset, used in error
#'   messages. Default is "dataset".
#' @return Invisible TRUE on success.
validate_data_structure <- function(data, required_cols, name = "dataset") {
  if (!is.data.frame(data)) {
    stop(paste0("validate_data_structure: '", name, "' is not a data.frame."))
  }
  if (!is.character(required_cols) || length(required_cols) == 0) {
    stop("validate_data_structure: 'required_cols' must be a non-empty character vector.")
  }

  missing_cols <- setdiff(required_cols, colnames(data))

  if (length(missing_cols) > 0) {
    stop(paste0("validate_data_structure: '", name, "' is missing ",
                length(missing_cols), " required column(s): ",
                paste(missing_cols, collapse = ", "),
                ". Available columns: ",
                paste(head(colnames(data), 20), collapse = ", "),
                if (ncol(data) > 20) " ..." else ""))
  }

  log_msg(paste0("Validated '", name, "': all ", length(required_cols),
                  " required columns present."))
  invisible(TRUE)
}


#' Filter out donor-parent check genotypes
#'
#' Removes rows whose BC3_ID matches the donor-parent check IDs specified in
#' config$data$check_ids (e.g., "713A", "745"). The recurrent parent
#' (e.g., "LD11") is retained because it is genetically representative
#' of the BC population background.
#'
#' @param data A data.frame. Must contain a "BC3_ID" column.
#' @param config List. Pipeline configuration with config$data$check_ids
#'   and config$data$exclude_checks.
#' @return The filtered data.frame (or unchanged if exclude_checks is FALSE
#'   or BC3_ID column is missing).
filter_donor_checks <- function(data, config) {
  if (!isTRUE(config$data$exclude_checks)) return(data)
  if (!"BC3_ID" %in% colnames(data)) return(data)

  check_ids <- config$data$check_ids
  if (is.null(check_ids) || length(check_ids) == 0L) return(data)

  # Match as character to handle mixed numeric/alphanumeric IDs
  id_chr <- as.character(data$BC3_ID)
  exclude_mask <- id_chr %in% as.character(check_ids)
  n_excluded <- sum(exclude_mask)

  if (n_excluded > 0L) {
    data <- data[!exclude_mask, , drop = FALSE]
    log_msg(paste0("Excluded ", n_excluded, " rows from donor-parent checks (",
                    paste(check_ids, collapse = ", "), "). ",
                    nrow(data), " rows remaining."))
  }
  data
}


#' Validate that the target variable is constant within each Plot_ID
#'
#' Checks whether the target variable has a single unique value per plot.
#' This guards against data aggregation errors where a plot-level yield
#' value varies across observations within the same plot.
#'
#' @param data A data.frame. Must contain a "Plot_ID" column and the
#'   column specified by target_var.
#' @param target_var Character. The name of the target variable column.
#' @return Invisible TRUE if validation passes. Issues a warning and returns
#'   invisible FALSE if any plots have non-constant target values.
validate_target_constant_per_plot <- function(data, target_var) {
  if (!is.data.frame(data)) {
    stop("validate_target_constant_per_plot: 'data' must be a data.frame.")
  }
  if (!is.character(target_var) || length(target_var) != 1) {
    stop("validate_target_constant_per_plot: 'target_var' must be a single character string.")
  }
  if (!"Plot_ID" %in% colnames(data)) {
    stop("validate_target_constant_per_plot: 'data' must contain a 'Plot_ID' column.")
  }
  if (!target_var %in% colnames(data)) {
    stop(paste0("validate_target_constant_per_plot: '", target_var,
                "' not found in data columns."))
  }

  # Check number of unique target values per Plot_ID (within Location,

  # since Plot_ID numbers repeat across SF and EF)
  if ("Location" %in% colnames(data)) {
    group_key <- paste(data[["Location"]], data[["Plot_ID"]], sep = "_")
  } else {
    group_key <- data[["Plot_ID"]]
  }
  unique_per_plot <- tapply(data[[target_var]], group_key,
                             function(x) length(unique(x[!is.na(x)])))
  problematic <- names(unique_per_plot[unique_per_plot > 1])

  if (length(problematic) > 0) {
    warning(paste0("Target variable '", target_var,
                   "' is NOT constant within ", length(problematic),
                   " plot(s): ",
                   paste(head(problematic, 10), collapse = ", "),
                   if (length(problematic) > 10) " ..." else "",
                   ". This may indicate a data aggregation error."))
    log_msg(paste0("WARNING: Target '", target_var,
                    "' varies within ", length(problematic), " plots."),
            level = "WARN")
    return(invisible(FALSE))
  }

  log_msg(paste0("Validated: '", target_var,
                  "' is constant within all ", length(unique_per_plot),
                  " plots."))
  invisible(TRUE)
}
