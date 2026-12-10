###############################################################################
#                                                                             #
#   Soybean Remote Sensing Pipeline -- Post-Extraction Validation             #
#                                                                             #
#   Validates the extracted per-plot spectral statistics produced by          #
#   00a_extract_satellite.R and 00b_extract_uav.R.  This script is run        #
#   AFTER extraction to catch data quality issues before the data enters      #
#   downstream modeling steps.                                                #
#                                                                             #
#   Validation checks:                                                        #
#     1. NDVI range: median should be 0.2--0.9 for growing-season dates       #
#     2. Pixel count distributions per field/platform                         #
#     3. Band assignment check (negative NDVI flags)                          #
#     4. Missing data and anomalous value detection                           #
#     5. Band reflectance ordering: NIR > Red_edge > visible bands            #
#        (detects band config mismatches, especially for satellite            #
#         where band ordering changes between early/late season)              #
#                                                                             #
#   Outputs:                                                                  #
#     - validation_report.csv    (per-file summary)                           #
#     - validation_band_flags.csv (files with suspected band swaps)           #
#     - Console summary                                                       #
#                                                                             #
#   Dependencies:                                                             #
#     - config/config.R          (PROJECT_ROOT, CONFIG)                       #
#     - 00_config_extraction.R   (EXTRACTION_CONFIG)                          #
#     - R/utils_common.R         (log_msg, ensure_dir)                        #
#     - Packages: data.table                                                  #
#                                                                             #
#   Author:  Bishal G. Tamang                                                 #
#                                                                             #
###############################################################################


# =============================================================================
# 0. SETUP
# =============================================================================

# Source central config -- works both when source()'d and run interactively
config_path <- tryCatch({
  script_dir <- dirname(sys.frame(1)$ofile)
  file.path(normalizePath(file.path(script_dir, ".."), winslash = "/",
                           mustWork = FALSE), "config", "config.R")
}, error = function(e) {
  # Interactive / RStudio "Run" mode: fall back to working directory
  file.path("config", "config.R")
})
if (!file.exists(config_path)) {
  config_path <- file.path("config", "config.R")
}
source(config_path)

source(file.path(PROJECT_ROOT, "00_image_processing", "00_config_extraction.R"))
source(file.path(PROJECT_ROOT, "R", "utils_common.R"))

suppressPackageStartupMessages({
  library(data.table)
})

# Initialize log
VAL_LOG <- file.path(
  EXTRACTION_CONFIG$log_dir,
  paste0("validation_", format(Sys.time(), "%Y%m%d_%H%M%S"), ".log")
)
ensure_dir(dirname(VAL_LOG))

# Output directory for validation reports
VAL_OUTPUT <- file.path(EXTRACTION_CONFIG$qc_output_dir, "validation")
ensure_dir(VAL_OUTPUT)

log_msg("=== Post-Extraction Validation Started ===", log_file = VAL_LOG)


# =============================================================================
# 1. FIND AND LOAD ALL EXTRACTED CSVs
# =============================================================================
#' Load all extracted CSV files from the data/extracted/ directory
#'
#' Searches recursively for CSV files produced by the extraction scripts.
#' Returns a list of data.frames with metadata about each file.
#'
#' @param extracted_dir Character. Path to data/extracted/.
#' @param log_file Character or NULL. Path to log file.
#' @return A list with two components:
#'   - data: list of data.frames (one per CSV file)
#'   - meta: data.frame with file paths, platform, field info

load_all_extracted <- function(extracted_dir, log_file = NULL) {

  csv_files <- list.files(extracted_dir, pattern = "\\.csv$",
                          full.names = TRUE, recursive = TRUE)

  # Exclude combined/master files from per-file analysis
  # (they duplicate per-date data)
  csv_files <- csv_files[!grepl("_all_combined\\.csv$", csv_files)]

  if (length(csv_files) == 0) {
    log_msg(paste0("No extraction CSVs found in: ", extracted_dir),
            level = "WARN", log_file = log_file)
    return(list(data = list(), meta = data.frame()))
  }

  log_msg(paste0("Found ", length(csv_files), " extraction CSV file(s)."),
          log_file = log_file)

  data_list <- vector("list", length(csv_files))
  meta_list <- vector("list", length(csv_files))

  for (i in seq_along(csv_files)) {
    fpath <- csv_files[i]
    fname <- basename(fpath)

    # Infer platform from directory structure or filename
    platform <- NA_character_
    if (grepl("Satellite", fpath, ignore.case = TRUE) ||
        grepl("^satellite_", fname, ignore.case = TRUE)) {
      platform <- "Satellite"
    } else if (grepl("UAV", fpath, ignore.case = TRUE) ||
               grepl("^uav_", fname, ignore.case = TRUE)) {
      platform <- "UAV"
    }

    # Infer field from filename pattern (e.g., satellite_SF_7_1_24.csv)
    field <- NA_character_
    for (f in EXTRACTION_CONFIG$fields) {
      if (grepl(paste0("_", f, "_"), fname)) {
        field <- f
        break
      }
    }

    df <- tryCatch(
      utils::read.csv(fpath, stringsAsFactors = FALSE),
      error = function(e) {
        log_msg(paste0("Failed to read: ", fpath, " -- ", e$message),
                level = "ERROR", log_file = log_file)
        return(NULL)
      }
    )

    if (is.null(df)) next

    data_list[[i]] <- df
    meta_list[[i]] <- data.frame(
      file      = fpath,
      filename  = fname,
      platform  = platform,
      field     = field,
      n_plots   = nrow(df),
      n_cols    = ncol(df),
      stringsAsFactors = FALSE
    )

    log_msg(paste0("  Loaded: ", fname, " (", nrow(df), " plots, ",
                   ncol(df), " cols, platform=", platform,
                   ", field=", field, ")"),
            log_file = log_file)
  }

  # Remove NULLs
  valid <- !sapply(data_list, is.null)
  data_list <- data_list[valid]
  meta_df   <- do.call(rbind, meta_list[valid])

  return(list(data = data_list, meta = meta_df))
}


# =============================================================================
# 2. NDVI RANGE CHECK
# =============================================================================
#' Check NDVI values across all extracted datasets
#'
#' For growing-season vegetation dates, the median NDVI (across all plots)
#' should fall between 0.2 and 0.9.  Values outside this range suggest:
#'   - < 0.2: possible bare soil, wrong date, or band assignment error
#'   - > 0.9: possible sensor saturation or scaling issue
#'   - Negative median: almost certainly a band assignment error
#'
#' @param data_list List of data.frames from extraction.
#' @param meta_df data.frame of file metadata.
#' @param ndvi_range Numeric vector of length 2. Expected [min, max].
#' @param log_file Character or NULL. Path to log file.
#' @return data.frame of NDVI check results per file.

check_ndvi_ranges <- function(data_list, meta_df, ndvi_range, log_file = NULL) {

  log_msg("--- NDVI Range Check ---", log_file = log_file)

  results <- vector("list", length(data_list))

  for (i in seq_along(data_list)) {
    df   <- data_list[[i]]
    fname <- meta_df$filename[i]

    # Look for NDVI_Mean or NDVI_Median column
    ndvi_col <- NULL
    if ("NDVI_Mean" %in% colnames(df)) {
      ndvi_col <- "NDVI_Mean"
    } else if ("NDVI_Median" %in% colnames(df)) {
      ndvi_col <- "NDVI_Median"
    }

    if (is.null(ndvi_col)) {
      results[[i]] <- data.frame(
        filename       = fname,
        ndvi_column    = NA_character_,
        n_plots        = nrow(df),
        median_ndvi    = NA_real_,
        min_ndvi       = NA_real_,
        max_ndvi       = NA_real_,
        pct_in_range   = NA_real_,
        pct_negative   = NA_real_,
        flag_range     = FALSE,
        flag_negative  = FALSE,
        flag_band_swap = FALSE,
        stringsAsFactors = FALSE
      )
      log_msg(paste0("  ", fname, ": No NDVI column found."),
              level = "WARN", log_file = log_file)
      next
    }

    ndvi_vals <- df[[ndvi_col]]
    ndvi_valid <- ndvi_vals[!is.na(ndvi_vals)]
    n_valid <- length(ndvi_valid)

    if (n_valid == 0) {
      results[[i]] <- data.frame(
        filename       = fname,
        ndvi_column    = ndvi_col,
        n_plots        = nrow(df),
        median_ndvi    = NA_real_,
        min_ndvi       = NA_real_,
        max_ndvi       = NA_real_,
        pct_in_range   = NA_real_,
        pct_negative   = NA_real_,
        flag_range     = TRUE,
        flag_negative  = TRUE,
        flag_band_swap = TRUE,
        stringsAsFactors = FALSE
      )
      log_msg(paste0("  ", fname, ": All NDVI values are NA."),
              level = "WARN", log_file = log_file)
      next
    }

    med_ndvi     <- median(ndvi_valid)
    min_ndvi     <- min(ndvi_valid)
    max_ndvi     <- max(ndvi_valid)
    n_in_range   <- sum(ndvi_valid >= ndvi_range[1] & ndvi_valid <= ndvi_range[2])
    pct_in_range <- round(n_in_range / n_valid * 100, 1)
    n_negative   <- sum(ndvi_valid < 0)
    pct_negative <- round(n_negative / n_valid * 100, 1)

    # Flags
    flag_range     <- med_ndvi < ndvi_range[1] || med_ndvi > ndvi_range[2]
    flag_negative  <- pct_negative > 10  # More than 10% negative
    # Strong band swap signal: median NDVI negative with many plots
    flag_band_swap <- med_ndvi < 0 && n_valid >= 5

    results[[i]] <- data.frame(
      filename       = fname,
      ndvi_column    = ndvi_col,
      n_plots        = nrow(df),
      median_ndvi    = round(med_ndvi, 4),
      min_ndvi       = round(min_ndvi, 4),
      max_ndvi       = round(max_ndvi, 4),
      pct_in_range   = pct_in_range,
      pct_negative   = pct_negative,
      flag_range     = flag_range,
      flag_negative  = flag_negative,
      flag_band_swap = flag_band_swap,
      stringsAsFactors = FALSE
    )

    # Console output
    status <- if (flag_band_swap) {
      "BAND SWAP SUSPECTED"
    } else if (flag_range) {
      "OUT OF RANGE"
    } else {
      "OK"
    }
    log_msg(paste0("  ", fname, ": median NDVI = ", round(med_ndvi, 3),
                   " [", round(min_ndvi, 3), ", ", round(max_ndvi, 3), "]",
                   " in-range: ", pct_in_range, "% -- ", status),
            log_file = log_file)
  }

  ndvi_results <- do.call(rbind, results)
  return(ndvi_results)
}


# =============================================================================
# 3. PIXEL COUNT DISTRIBUTION CHECK
# =============================================================================
#' Analyze pixel count distributions per field and platform
#'
#' Checks that plots have a reasonable number of pixels and flags outlier
#' pixel counts (too few or too many).  Low pixel counts suggest geometric
#' misalignment or small/irregular plot shapes.
#'
#' @param data_list List of data.frames from extraction.
#' @param meta_df data.frame of file metadata.
#' @param log_file Character or NULL. Path to log file.
#' @return data.frame of pixel count summaries.

check_pixel_counts <- function(data_list, meta_df, log_file = NULL) {

  log_msg("--- Pixel Count Distribution Check ---", log_file = log_file)

  results <- vector("list", length(data_list))

  for (i in seq_along(data_list)) {
    df    <- data_list[[i]]
    fname <- meta_df$filename[i]

    # Find PixelCount columns (take the first one, usually NDVI_PixelCount
    # or the first band's PixelCount)
    pc_cols <- grep("_PixelCount$", colnames(df), value = TRUE)
    if (length(pc_cols) == 0) {
      results[[i]] <- data.frame(
        filename       = fname,
        pixel_col_used = NA_character_,
        n_plots        = nrow(df),
        min_pixels     = NA_real_,
        median_pixels  = NA_real_,
        max_pixels     = NA_real_,
        n_below_30     = NA_integer_,
        pct_below_30   = NA_real_,
        stringsAsFactors = FALSE
      )
      log_msg(paste0("  ", fname, ": No PixelCount columns found."),
              level = "WARN", log_file = log_file)
      next
    }

    pc_col <- pc_cols[1]
    counts <- df[[pc_col]]
    counts_valid <- counts[!is.na(counts)]

    if (length(counts_valid) == 0) {
      results[[i]] <- data.frame(
        filename       = fname,
        pixel_col_used = pc_col,
        n_plots        = nrow(df),
        min_pixels     = NA_real_,
        median_pixels  = NA_real_,
        max_pixels     = NA_real_,
        n_below_30     = NA_integer_,
        pct_below_30   = NA_real_,
        stringsAsFactors = FALSE
      )
      next
    }

    n_below_30  <- sum(counts_valid < 30)
    pct_below_30 <- round(n_below_30 / length(counts_valid) * 100, 1)

    results[[i]] <- data.frame(
      filename       = fname,
      pixel_col_used = pc_col,
      n_plots        = nrow(df),
      min_pixels     = min(counts_valid),
      median_pixels  = median(counts_valid),
      max_pixels     = max(counts_valid),
      n_below_30     = n_below_30,
      pct_below_30   = pct_below_30,
      stringsAsFactors = FALSE
    )

    log_msg(paste0("  ", fname, ": pixels [",
                   min(counts_valid), ", ",
                   round(median(counts_valid)), ", ",
                   max(counts_valid), "] ",
                   n_below_30, " plots below 30 (",
                   pct_below_30, "%)"),
            log_file = log_file)
  }

  pc_results <- do.call(rbind, results)
  return(pc_results)
}


# =============================================================================
# 4. BAND ASSIGNMENT FLAG SUMMARY
# =============================================================================
#' Summarize band assignment flags across all dates
#'
#' Identifies dates where the NDVI sanity check in the extraction script
#' may have triggered a warning.  Cross-references with the QC reports
#' if available.
#'
#' @param ndvi_results data.frame from check_ndvi_ranges().
#' @param log_file Character or NULL. Path to log file.
#' @return data.frame of suspected band assignment issues.

summarize_band_flags <- function(ndvi_results, log_file = NULL) {

  log_msg("--- Band Assignment Flag Summary ---", log_file = log_file)

  flagged <- ndvi_results[ndvi_results$flag_band_swap == TRUE, , drop = FALSE]

  if (nrow(flagged) == 0) {
    log_msg("No band assignment issues detected.", log_file = log_file)
  } else {
    log_msg(paste0("WARNING: ", nrow(flagged),
                   " file(s) with suspected band assignment errors:"),
            level = "WARN", log_file = log_file)
    for (j in seq_len(nrow(flagged))) {
      log_msg(paste0("  - ", flagged$filename[j],
                     ": median NDVI = ", flagged$median_ndvi[j],
                     ", ", flagged$pct_negative[j], "% negative"),
              level = "WARN", log_file = log_file)
    }
  }

  return(flagged)
}


# =============================================================================
# 5. MISSING DATA AND ANOMALY CHECK
# =============================================================================
#' Check for missing data and anomalous values in extracted features
#'
#' Scans all feature columns for:
#'   - Proportion of NA values
#'   - Infinite values
#'   - Unexpected zeros (which may indicate failed extraction)
#'
#' @param data_list List of data.frames from extraction.
#' @param meta_df data.frame of file metadata.
#' @param log_file Character or NULL. Path to log file.
#' @return data.frame of missing data summaries.

check_missing_data <- function(data_list, meta_df, log_file = NULL) {

  log_msg("--- Missing Data and Anomaly Check ---", log_file = log_file)

  results <- vector("list", length(data_list))

  for (i in seq_along(data_list)) {
    df    <- data_list[[i]]
    fname <- meta_df$filename[i]

    # Get numeric columns (exclude metadata like plot_id, Field, etc.)
    num_cols <- colnames(df)[sapply(df, is.numeric)]
    if (length(num_cols) == 0) {
      results[[i]] <- data.frame(
        filename    = fname,
        n_features  = 0L,
        pct_na      = NA_real_,
        n_inf       = 0L,
        n_all_zero  = 0L,
        stringsAsFactors = FALSE
      )
      next
    }

    total_cells <- nrow(df) * length(num_cols)
    na_count    <- sum(is.na(df[, num_cols, drop = FALSE]))
    pct_na      <- round(na_count / max(total_cells, 1) * 100, 2)

    # Check for infinite values
    inf_count <- sum(sapply(df[, num_cols, drop = FALSE], function(x) {
      sum(is.infinite(x))
    }))

    # Check for columns that are all zero (possible failed extraction)
    all_zero <- sum(sapply(df[, num_cols, drop = FALSE], function(x) {
      all(x == 0, na.rm = TRUE) && sum(!is.na(x)) > 0
    }))

    results[[i]] <- data.frame(
      filename    = fname,
      n_features  = length(num_cols),
      pct_na      = pct_na,
      n_inf       = inf_count,
      n_all_zero  = all_zero,
      stringsAsFactors = FALSE
    )

    status_parts <- character(0)
    if (pct_na > 10)    status_parts <- c(status_parts,
                                           paste0(pct_na, "% NA"))
    if (inf_count > 0)  status_parts <- c(status_parts,
                                           paste0(inf_count, " Inf values"))
    if (all_zero > 0)   status_parts <- c(status_parts,
                                           paste0(all_zero, " all-zero cols"))

    if (length(status_parts) > 0) {
      log_msg(paste0("  ", fname, ": ", paste(status_parts, collapse = ", ")),
              level = "WARN", log_file = log_file)
    } else {
      log_msg(paste0("  ", fname, ": ", pct_na, "% NA, no anomalies."),
              log_file = log_file)
    }
  }

  missing_results <- do.call(rbind, results)
  return(missing_results)
}


# =============================================================================
# 6. BAND REFLECTANCE ORDERING CHECK
# =============================================================================
#' Validate physical reflectance ordering across spectral bands
#'
#' For healthy vegetation canopies the median reflectance must follow:
#'   NIR > Red_edge > visible bands (Red, Green, Blue, Deep_blue)
#'
#' A violation of this ordering is a strong indicator that the band
#' assignment in the extraction config does not match the actual image.
#' This matters most for the satellite imagery, where the band order
#' changes between early-season and late-season acquisitions.
#'
#' @param data_list List of data.frames from extraction.
#' @param meta_df data.frame of file metadata.
#' @param log_file Character or NULL. Path to log file.
#' @return data.frame of reflectance ordering results per file.

check_reflectance_ordering <- function(data_list, meta_df, log_file = NULL) {

  log_msg("--- Band Reflectance Ordering Check ---", log_file = log_file)

  results <- vector("list", length(data_list))

  for (i in seq_along(data_list)) {
    df    <- data_list[[i]]
    fname <- meta_df$filename[i]

    # Identify available band mean columns
    nir_col   <- if ("NIR_Mean" %in% colnames(df))       "NIR_Mean"       else NULL
    re_col    <- if ("Red_edge_Mean" %in% colnames(df))  "Red_edge_Mean"  else NULL
    red_col   <- if ("Red_Mean" %in% colnames(df))       "Red_Mean"       else NULL
    green_col <- if ("Green_Mean" %in% colnames(df))     "Green_Mean"     else NULL
    blue_col  <- if ("Blue_Mean" %in% colnames(df))      "Blue_Mean"      else NULL
    db_col    <- if ("Deep_blue_Mean" %in% colnames(df)) "Deep_blue_Mean" else NULL

    # Need at minimum NIR and Red_edge to check ordering
    if (is.null(nir_col) || is.null(re_col)) {
      results[[i]] <- data.frame(
        filename         = fname,
        nir_median       = NA_real_,
        rededge_median   = NA_real_,
        red_median       = NA_real_,
        green_median     = NA_real_,
        flag_nir_gt_re   = NA,
        flag_nir_gt_vis  = NA,
        flag_re_gt_vis   = NA,
        flag_refl_order  = FALSE,
        stringsAsFactors = FALSE
      )
      log_msg(paste0("  ", fname, ": NIR/Red_edge columns not found, skipped."),
              level = "WARN", log_file = log_file)
      next
    }

    # Compute median reflectance across all plots for each band
    nir_med   <- median(df[[nir_col]],   na.rm = TRUE)
    re_med    <- median(df[[re_col]],    na.rm = TRUE)
    red_med   <- if (!is.null(red_col))   median(df[[red_col]],   na.rm = TRUE) else NA_real_
    green_med <- if (!is.null(green_col)) median(df[[green_col]], na.rm = TRUE) else NA_real_

    # Collect all visible-band medians
    vis_meds <- c(red_med, green_med)
    if (!is.null(blue_col)) vis_meds <- c(vis_meds, median(df[[blue_col]], na.rm = TRUE))
    if (!is.null(db_col))   vis_meds <- c(vis_meds, median(df[[db_col]],   na.rm = TRUE))
    vis_meds <- vis_meds[!is.na(vis_meds)]

    # Check 1: NIR > Red_edge (always true for healthy vegetation)
    nir_gt_re <- nir_med > re_med

    # Check 2: NIR > all visible bands
    nir_gt_vis <- if (length(vis_meds) > 0) all(nir_med > vis_meds) else NA

    # Check 3: Red_edge > all visible bands
    re_gt_vis <- if (length(vis_meds) > 0) all(re_med > vis_meds) else NA

    # Overall flag: fails if NIR is NOT the highest band
    flag_order <- !isTRUE(nir_gt_re) || !isTRUE(nir_gt_vis)

    results[[i]] <- data.frame(
      filename         = fname,
      nir_median       = round(nir_med, 4),
      rededge_median   = round(re_med, 4),
      red_median       = round(red_med, 4),
      green_median     = round(green_med, 4),
      flag_nir_gt_re   = nir_gt_re,
      flag_nir_gt_vis  = nir_gt_vis,
      flag_re_gt_vis   = re_gt_vis,
      flag_refl_order  = flag_order,
      stringsAsFactors = FALSE
    )

    status <- if (flag_order) "BAND ORDER VIOLATION" else "OK"
    log_msg(paste0("  ", fname,
                   ": NIR=", round(nir_med, 3),
                   " RE=", round(re_med, 3),
                   " Red=", round(red_med, 3),
                   " Grn=", round(green_med, 3),
                   " -- NIR>RE:", nir_gt_re,
                   " NIR>Vis:", nir_gt_vis,
                   " RE>Vis:", re_gt_vis,
                   " -- ", status),
            log_file = log_file)
  }

  refl_results <- do.call(rbind, results)
  return(refl_results)
}


# =============================================================================
# 7. SUMMARY REPORT GENERATION
# =============================================================================
#' Generate the validation summary
#'
#' Combines all check results into a single report CSV and prints a
#' console summary.
#'
#' @param ndvi_results data.frame from check_ndvi_ranges().
#' @param pc_results data.frame from check_pixel_counts().
#' @param missing_results data.frame from check_missing_data().
#' @param band_flags data.frame from summarize_band_flags().
#' @param refl_results data.frame from check_reflectance_ordering().
#' @param meta_df data.frame of file metadata.
#' @param output_dir Character. Directory for output files.
#' @param log_file Character or NULL. Path to log file.
#' @return Invisible NULL.

generate_validation_report <- function(ndvi_results, pc_results,
                                        missing_results, band_flags,
                                        refl_results, meta_df,
                                        output_dir, log_file = NULL) {

  log_msg("=== VALIDATION SUMMARY ===", log_file = log_file)
  ensure_dir(output_dir)

  # ---- Merge results into a single per-file summary -------------------------
  report <- meta_df[, c("filename", "platform", "field", "n_plots"), drop = FALSE]

  # Merge NDVI results
  if (!is.null(ndvi_results) && nrow(ndvi_results) > 0) {
    ndvi_merge <- ndvi_results[, c("filename", "median_ndvi", "pct_in_range",
                                    "pct_negative", "flag_range",
                                    "flag_band_swap"), drop = FALSE]
    report <- merge(report, ndvi_merge, by = "filename", all.x = TRUE)
  }

  # Merge pixel count results
  if (!is.null(pc_results) && nrow(pc_results) > 0) {
    pc_merge <- pc_results[, c("filename", "median_pixels", "min_pixels",
                                "n_below_30", "pct_below_30"), drop = FALSE]
    report <- merge(report, pc_merge, by = "filename", all.x = TRUE)
  }

  # Merge missing data results
  if (!is.null(missing_results) && nrow(missing_results) > 0) {
    miss_merge <- missing_results[, c("filename", "pct_na", "n_inf",
                                       "n_all_zero"), drop = FALSE]
    report <- merge(report, miss_merge, by = "filename", all.x = TRUE)
  }

  # Merge reflectance ordering results
  if (!is.null(refl_results) && nrow(refl_results) > 0) {
    refl_merge <- refl_results[, c("filename", "nir_median", "rededge_median",
                                    "red_median", "green_median",
                                    "flag_refl_order"), drop = FALSE]
    report <- merge(report, refl_merge, by = "filename", all.x = TRUE)
  }

  # Overall flag
  report$validation_pass <- TRUE
  if ("flag_band_swap" %in% colnames(report)) {
    report$validation_pass <- report$validation_pass &
      !isTRUE(report$flag_band_swap)
  }
  if ("flag_range" %in% colnames(report)) {
    report$validation_pass <- report$validation_pass &
      !(report$flag_range %in% TRUE)
  }
  if ("pct_below_30" %in% colnames(report)) {
    report$validation_pass <- report$validation_pass &
      (is.na(report$pct_below_30) | report$pct_below_30 < 50)
  }
  if ("pct_na" %in% colnames(report)) {
    report$validation_pass <- report$validation_pass &
      (is.na(report$pct_na) | report$pct_na < 50)
  }
  if ("flag_refl_order" %in% colnames(report)) {
    report$validation_pass <- report$validation_pass &
      !(report$flag_refl_order %in% TRUE)
  }

  # ---- Write report CSV -----------------------------------------------------
  report_file <- file.path(output_dir, "validation_report.csv")
  utils::write.csv(report, report_file, row.names = FALSE)
  log_msg(paste0("Validation report written to: ", report_file),
          log_file = log_file)

  # ---- Write band flag details -----------------------------------------------
  if (!is.null(band_flags) && nrow(band_flags) > 0) {
    flag_file <- file.path(output_dir, "validation_band_flags.csv")
    utils::write.csv(band_flags, flag_file, row.names = FALSE)
    log_msg(paste0("Band flag details written to: ", flag_file),
            log_file = log_file)
  }

  # ---- Console Summary -------------------------------------------------------
  n_files  <- nrow(report)
  n_pass   <- sum(report$validation_pass, na.rm = TRUE)
  n_fail   <- n_files - n_pass

  log_msg("", log_file = log_file)
  log_msg("====================================================",
          log_file = log_file)
  log_msg(paste0("  VALIDATION COMPLETE: ", n_files, " files checked"),
          log_file = log_file)
  log_msg(paste0("  PASSED: ", n_pass, " / ", n_files),
          log_file = log_file)
  log_msg(paste0("  FLAGGED: ", n_fail, " / ", n_files),
          log_file = log_file)
  log_msg("====================================================",
          log_file = log_file)

  if (n_fail > 0) {
    log_msg("", log_file = log_file)
    log_msg("Flagged files:", level = "WARN", log_file = log_file)
    failed <- report[!report$validation_pass, , drop = FALSE]
    for (j in seq_len(nrow(failed))) {
      reasons <- character(0)
      if ("flag_band_swap" %in% colnames(failed) &&
          isTRUE(failed$flag_band_swap[j])) {
        reasons <- c(reasons, "BAND SWAP SUSPECTED")
      }
      if ("flag_range" %in% colnames(failed) &&
          isTRUE(failed$flag_range[j])) {
        reasons <- c(reasons, paste0("NDVI out of range (",
                                      failed$median_ndvi[j], ")"))
      }
      if ("pct_below_30" %in% colnames(failed) &&
          !is.na(failed$pct_below_30[j]) && failed$pct_below_30[j] >= 50) {
        reasons <- c(reasons, paste0(failed$pct_below_30[j],
                                      "% plots below 30 pixels"))
      }
      if ("pct_na" %in% colnames(failed) &&
          !is.na(failed$pct_na[j]) && failed$pct_na[j] >= 50) {
        reasons <- c(reasons, paste0(failed$pct_na[j], "% NA values"))
      }
      if ("flag_refl_order" %in% colnames(failed) &&
          isTRUE(failed$flag_refl_order[j])) {
        reasons <- c(reasons, paste0("REFLECTANCE ORDER VIOLATION (NIR=",
                                      failed$nir_median[j], ", RE=",
                                      failed$rededge_median[j], ")"))
      }

      log_msg(paste0("  - ", failed$filename[j], ": ",
                     paste(reasons, collapse = "; ")),
              level = "WARN", log_file = log_file)
    }
  }

  # ---- HARD STOP on band errors ------------------------------------
  # Band swap and reflectance ordering violations mean ALL vegetation indices
  # are computed from wrong bands. This corrupts every downstream analysis.
  # The pipeline MUST NOT continue with bad data.
  n_band_swap <- sum(report$flag_band_swap %in% TRUE)
  n_refl_viol <- sum(report$flag_refl_order %in% TRUE)
  if (n_band_swap > 0 || n_refl_viol > 0) {
    log_msg("", log_file = log_file)
    log_msg(paste0(
      "===========================================================\n",
      "  ERROR: EXTRACTION CANNOT PROCEED\n",
      "  ", n_band_swap, " file(s) with BAND SWAP errors\n",
      "  ", n_refl_viol, " file(s) with REFLECTANCE ORDER violations\n",
      "  \n",
      "  These files have bands assigned to the wrong spectral\n",
      "  names. ALL vegetation indices and downstream models will\n",
      "  be INVALID if this data is used.\n",
      "  \n",
      "  Fix the band configuration in 00_config_extraction.R,\n",
      "  then run the extraction and the validation again.\n",
      "==========================================================="
    ), level = "ERROR", log_file = log_file)

    stop("VALIDATION FAILED: ", n_band_swap, " band swap(s) and ",
         n_refl_viol, " reflectance order violation(s) detected. ",
         "See validation_report.csv for details. ",
         "Fix band configuration before proceeding.")
  }

  log_msg("", log_file = log_file)

  invisible(NULL)
}


# =============================================================================
# MAIN EXECUTION
# =============================================================================

run_validation <- function() {

  log_msg("Starting post-extraction validation...", log_file = VAL_LOG)

  # ---- Step 1: Load all extracted data ---------------------------------------
  loaded <- load_all_extracted(EXTRACTION_CONFIG$output_dir, VAL_LOG)

  if (length(loaded$data) == 0) {
    log_msg("No extraction data found. Cannot validate. Exiting.",
            level = "ERROR", log_file = VAL_LOG)
    return(invisible(NULL))
  }

  # ---- Step 2: NDVI range check ---------------------------------------------
  ndvi_results <- check_ndvi_ranges(
    loaded$data, loaded$meta,
    EXTRACTION_CONFIG$qc$ndvi_range,
    VAL_LOG
  )

  # ---- Step 3: Pixel count distributions ------------------------------------
  pc_results <- check_pixel_counts(loaded$data, loaded$meta, VAL_LOG)

  # ---- Step 4: Band assignment flags ----------------------------------------
  band_flags <- summarize_band_flags(ndvi_results, VAL_LOG)

  # ---- Step 5: Missing data and anomalies -----------------------------------
  missing_results <- check_missing_data(loaded$data, loaded$meta, VAL_LOG)

  # ---- Step 6: Band reflectance ordering ------------------------------------
  refl_results <- check_reflectance_ordering(loaded$data, loaded$meta, VAL_LOG)


  # ---- Step 7: Generate summary report --------------------------------------
  generate_validation_report(ndvi_results, pc_results, missing_results,
                              band_flags, refl_results, loaded$meta,
                              VAL_OUTPUT, VAL_LOG)

  log_msg("=== Post-Extraction Validation Finished ===", log_file = VAL_LOG)
  invisible(NULL)
}

# Execute
run_validation()
