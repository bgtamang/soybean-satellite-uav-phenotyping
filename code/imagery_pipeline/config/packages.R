###############################################################################
#                                                                             #
#   Soybean Remote Sensing Pipeline -- Package Dependency Management          #
#                                                                             #
#   Defines all R packages required by the pipeline, their minimum versions,  #
#   and a validation function that checks availability before any analysis    #
#   script runs.                                                              #
#                                                                             #
#   Usage:                                                                    #
#     source("config/packages.R")                                             #
#     validate_packages()            # stops with a clear message on failure  #
#     load_packages()                # library() all required packages        #
#                                                                             #
#   Author:  Bishal G. Tamang                                                 #
#                                                                             #
###############################################################################


# =============================================================================
# REQUIRED PACKAGES
# =============================================================================
# Each entry is a named list:
#   package  -- CRAN (or Bioconductor) package name
#   min_ver  -- minimum acceptable version string (NA = any version)
#   purpose  -- short description of why the pipeline needs it
#
# Grouped by functional role for clarity.

REQUIRED_PACKAGES <- list(

  # ---------------------------------------------------------------------------
  # Spatial / Raster  (group = "spatial")
  # Only needed for image extraction.  The model steps skip this group.
  # ---------------------------------------------------------------------------
  list(package = "terra",       min_ver = "1.7.0", group = "spatial",
       purpose = "Raster I/O, extraction, and spatial operations (replaces raster)"),
  list(package = "sf",          min_ver = "1.0.0", group = "spatial",
       purpose = "Simple-features vector data for plot shapefiles"),

  # ---------------------------------------------------------------------------
  # Data manipulation  (group = "core")
  # ---------------------------------------------------------------------------
  list(package = "data.table",  min_ver = "1.14.0", group = "core",
       purpose = "High-performance data wrangling for large extracted tables"),
  list(package = "dplyr",       min_ver = "1.1.0", group = "core",
       purpose = "Readable data transformation pipelines"),
  list(package = "stringr",     min_ver = "1.5.0", group = "core",
       purpose = "String manipulation for parsing file names and band labels"),

  # ---------------------------------------------------------------------------
  # Modeling -- Regularized regression  (group = "modeling")
  # ---------------------------------------------------------------------------
  list(package = "glmnet",      min_ver = "4.1.0", group = "modeling",
       purpose = "LASSO (alpha=1) and Ridge (alpha=0) regression via coordinate descent"),

  # ---------------------------------------------------------------------------
  # Modeling -- Partial Least Squares  (group = "modeling")
  # ---------------------------------------------------------------------------
  list(package = "pls",         min_ver = "2.8.0", group = "modeling",
       purpose = "Partial Least Squares regression with cross-validation"),

  # ---------------------------------------------------------------------------
  # Modeling -- Random Forest  (group = "modeling")
  # ---------------------------------------------------------------------------
  list(package = "randomForest", min_ver = "4.7.0", group = "modeling",
       purpose = "Breiman's random forest for regression and variable importance"),

  # ---------------------------------------------------------------------------
  # Modeling -- Gradient Boosting  (group = "modeling")
  # ---------------------------------------------------------------------------
  list(package = "xgboost",     min_ver = "1.7.0", group = "modeling",
       purpose = "Extreme Gradient Boosting with early stopping"),

  # ---------------------------------------------------------------------------
  # Modeling -- Support Vector Machine  (group = "modeling")
  # ---------------------------------------------------------------------------
  list(package = "e1071",       min_ver = "1.7.0", group = "modeling",
       purpose = "SVM (radial kernel) and kurtosis/skewness computations"),

  # ---------------------------------------------------------------------------
  # Modeling -- Multicollinearity diagnostics  (group = "modeling")
  # ---------------------------------------------------------------------------
  list(package = "car",         min_ver = "3.1.0", group = "modeling",
       purpose = "Variance Inflation Factor (VIF) for stepwise linear model"),

  # ---------------------------------------------------------------------------
  # Parallel processing  (group = "core")
  # ---------------------------------------------------------------------------
  list(package = "parallel",    min_ver = NA, group = "core",
       purpose = "Base R parallel backend (ships with R >= 2.14)"),

  # ---------------------------------------------------------------------------
  # Reading files  (group = "core")
  # ---------------------------------------------------------------------------
  list(package = "readr",       min_ver = "2.1.0", group = "core",
       purpose = "Fast CSV reading with type inference"),

  # ---------------------------------------------------------------------------
  # Statistics / Utilities  (group = "modeling")
  # ---------------------------------------------------------------------------
  list(package = "caret",       min_ver = "6.0.90", group = "modeling",
       purpose = "Near-zero variance filter and general preprocessing utilities")
)


# =============================================================================
# OPTIONAL (SUGGESTED) PACKAGES
# =============================================================================
# None at present.  validate_packages() warns but does not stop when an
# optional package is missing.

OPTIONAL_PACKAGES <- list()


# =============================================================================
# validate_packages()
# =============================================================================
#' Check that all required packages are installed and meet minimum version.
#'
#' @param stop_on_failure Logical. If TRUE (default), execution halts on the
#'   first missing or outdated package. If FALSE, a summary of all issues is
#'   printed and returned invisibly.
#' @return Invisibly returns a data.frame of check results.

validate_packages <- function(stop_on_failure = TRUE) {

  results <- data.frame(
    package    = character(),
    required   = character(),
    installed  = character(),
    status     = character(),
    stringsAsFactors = FALSE
  )

  # ---- Check required packages ---------------------------------------------
  for (pkg_info in REQUIRED_PACKAGES) {
    pkg_name <- pkg_info$package
    min_ver  <- pkg_info$min_ver

    if (!requireNamespace(pkg_name, quietly = TRUE)) {
      results <- rbind(results, data.frame(
        package   = pkg_name,
        required  = ifelse(is.na(min_ver), "any", as.character(min_ver)),
        installed = "NOT INSTALLED",
        status    = "MISSING",
        stringsAsFactors = FALSE
      ))
    } else {
      inst_ver <- as.character(utils::packageVersion(pkg_name))
      if (!is.na(min_ver) &&
          utils::compareVersion(inst_ver, as.character(min_ver)) < 0) {
        results <- rbind(results, data.frame(
          package   = pkg_name,
          required  = as.character(min_ver),
          installed = inst_ver,
          status    = "OUTDATED",
          stringsAsFactors = FALSE
        ))
      } else {
        results <- rbind(results, data.frame(
          package   = pkg_name,
          required  = ifelse(is.na(min_ver), "any", as.character(min_ver)),
          installed = inst_ver,
          status    = "OK",
          stringsAsFactors = FALSE
        ))
      }
    }
  }

  # ---- Check optional packages (warn only) ---------------------------------
  for (pkg_info in OPTIONAL_PACKAGES) {
    pkg_name <- pkg_info$package
    min_ver  <- pkg_info$min_ver

    if (!requireNamespace(pkg_name, quietly = TRUE)) {
      message("[packages] Optional package '", pkg_name, "' not installed (",
              pkg_info$purpose, ").")
    } else {
      inst_ver <- as.character(utils::packageVersion(pkg_name))
      if (!is.na(min_ver) &&
          utils::compareVersion(inst_ver, as.character(min_ver)) < 0) {
        message("[packages] Optional package '", pkg_name, "' version ",
                inst_ver, " < ", min_ver, " (", pkg_info$purpose, ").")
      }
    }
  }

  # ---- Report --------------------------------------------------------------
  failures <- results[results$status != "OK", , drop = FALSE]

  if (nrow(failures) > 0) {
    msg_lines <- paste0(
      "  - ", failures$package,
      " (need >= ", failures$required,
      ", have: ", failures$installed, ")"
    )
    full_msg <- paste0(
      "\n[packages] ", nrow(failures),
      " required package(s) missing or outdated:\n",
      paste(msg_lines, collapse = "\n"),
      "\n\nInstall with:\n  install.packages(c(",
      paste0('"', failures$package, '"', collapse = ", "),
      "))\n"
    )

    if (stop_on_failure) {
      stop(full_msg, call. = FALSE)
    } else {
      message(full_msg)
    }
  } else {
    message("[packages] All ", nrow(results),
            " required packages validated successfully.")
  }

  invisible(results)
}


# =============================================================================
# load_packages()
# =============================================================================
#' Attach all required packages via library().
#'
#' Call validate_packages() first to ensure everything is available.
#' Suppresses startup messages for a cleaner console.
#'
#' @param verbose Logical. If TRUE, prints each package as it loads.
#' @return NULL (invisible). Side effect: packages attached to search path.

load_packages <- function(verbose = FALSE, exclude_groups = NULL) {
  # First pass: check which packages are missing
  missing <- character(0)
  to_load <- list()
  for (pkg_info in REQUIRED_PACKAGES) {
    pkg_name <- pkg_info$package
    pkg_group <- pkg_info$group %||% "core"
    if (!is.null(exclude_groups) && pkg_group %in% exclude_groups) {
      next
    }
    if (!requireNamespace(pkg_name, quietly = TRUE)) {
      missing <- c(missing, pkg_name)
    } else {
      to_load[[length(to_load) + 1L]] <- pkg_name
    }
  }

  # Report ALL missing packages at once so user can install in one go
  if (length(missing) > 0L) {
    stop("[packages] ", length(missing), " required package(s) not installed:\n  ",
         paste(missing, collapse = ", "),
         "\n\nInstall with:\n  install.packages(c(",
         paste0('"', missing, '"', collapse = ", "), "))",
         call. = FALSE)
  }

  # Second pass: load all available packages
  for (pkg_name in to_load) {
    if (verbose) message("[packages] Loading: ", pkg_name)
    suppressPackageStartupMessages(
      library(pkg_name, character.only = TRUE)
    )
  }
  if (verbose) {
    message("[packages] Loaded ", length(to_load), " packages.")
  }
  invisible(NULL)
}


# =============================================================================
# install_missing_packages()
# =============================================================================
#' Convenience function to install any missing or outdated required packages.
#'
#' Uses utils::install.packages() from CRAN.  Run interactively before
#' submitting HPC jobs.
#'
#' @param repos Character. CRAN mirror URL.
#' @return NULL (invisible).

install_missing_packages <- function(
    repos = "https://cloud.r-project.org") {

  check <- validate_packages(stop_on_failure = FALSE)
  to_install <- check$package[check$status != "OK"]

  if (length(to_install) == 0) {
    message("[packages] Nothing to install -- all packages up to date.")
    return(invisible(NULL))
  }

  message("[packages] Installing: ", paste(to_install, collapse = ", "))
  utils::install.packages(to_install, repos = repos)
  message("[packages] Installation complete. Run validate_packages() again ",
          "to confirm.")
  invisible(NULL)
}
