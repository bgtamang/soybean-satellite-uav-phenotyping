###############################################################################
#                                                                             #
#   01b_temporal_mapping.R                                                    #
#   Soybean Remote Sensing Pipeline -- Data Harmonization Stage               #
#                                                                             #
#   Purpose:                                                                  #
#     Map image acquisition dates to Days After Planting (DAP), assign        #
#     timepoint labels from Folder_IDs, and add LAI measurement DAP from      #
#     the LAI_DAP_reference table.                                            #
#                                                                             #
#   Date Extraction:                                                          #
#     Folder/file names follow the pattern "Field_M-DD-YY" (e.g.,             #
#     "SF_7-15-24" = 7/15/2024). The date is parsed via regex and             #
#     validated to fall within the 2024 growing season (June--October);       #
#     dates outside this window are flagged.                                  #
#                                                                             #
#   Inputs (from HARMONIZE_ENV):                                              #
#     - HARMONIZE_ENV$merged_data                                             #
#     - HARMONIZE_ENV$folder_ids                                              #
#     - HARMONIZE_ENV$lai_dap_ref                                             #
#                                                                             #
#   Outputs (updates HARMONIZE_ENV):                                          #
#     - HARMONIZE_ENV$merged_data with columns:                               #
#         Acquisition_Date, DAP, Timepoint                                    #
#                                                                             #
#   Dependencies:                                                             #
#     - config/config.R (CONFIG$data$planting_dates)                          #
#     - R/utils_common.R (log_msg, format_duration)                           #
#     - dplyr, stringr                                                        #
#                                                                             #
#   Author:  Bishal G. Tamang                                                 #
#                                                                             #
###############################################################################

log_msg("=== 01b: Temporal Mapping ===")
step_start <- Sys.time()

suppressPackageStartupMessages({
  library(dplyr)
  library(stringr)
})

# ---- Validate inputs -------------------------------------------------------
if (!exists("HARMONIZE_ENV") || is.null(HARMONIZE_ENV$merged_data)) {
  stop("01b: HARMONIZE_ENV$merged_data not found. Run 01a first.", call. = FALSE)
}

merged_data <- HARMONIZE_ENV$merged_data

# Planting dates from config
planting_dates <- CONFIG$data$planting_dates
if (is.null(planting_dates) || length(planting_dates) == 0) {
  stop("01b: CONFIG$data$planting_dates is not defined.", call. = FALSE)
}

log_msg(paste0("Planting dates: ",
                paste(names(planting_dates), "=", planting_dates, collapse = ", ")))

# Define valid growing season window for date validation
# The 2024 growing season spans from early June (planting) through late
# October (harvest / maturity). Any acquisition date outside this range
# is likely a data entry error or mis-parsed folder name.
season_start <- as.Date("2024-06-01")
season_end   <- as.Date("2024-10-31")
log_msg(paste0("Valid season window: ", season_start, " to ", season_end))


# =============================================================================
# 1. EXTRACT ACQUISITION DATE FROM FOLDER/FILE NAME
# =============================================================================
# The folder naming convention is: {Field}_{M-DD-YY}
# For example: "SF_7-15-24" or "EF_8-02-24".
#
# We look for the date portion in either the "Folder" column (if present)
# or the "ProcessedFile" column.

extract_date_from_name <- function(name_string) {
  # Match pattern: one or two digit month, hyphen, one or two digit day,
  # hyphen, two digit year. Capture groups for M, DD, YY.
  # Examples: "7-15-24", "08-02-24", "6-5-24"
  pattern <- "(\\d{1,2})-(\\d{1,2})-(\\d{2})"

  match <- stringr::str_match(name_string, pattern)

  if (is.na(match[1, 1])) {
    return(NA_character_)
  }

  month <- as.integer(match[1, 2])
  day   <- as.integer(match[1, 3])
  year  <- as.integer(match[1, 4]) + 2000L  # Convert YY to YYYY (20xx)

  # Basic validation: month 1-12, day 1-31

  if (month < 1 || month > 12 || day < 1 || day > 31) {
    return(NA_character_)
  }

  # Construct date string and parse
  date_str <- sprintf("%04d-%02d-%02d", year, month, day)
  parsed <- tryCatch(as.Date(date_str), error = function(e) NA)

  if (is.na(parsed)) {
    return(NA_character_)
  }

  return(as.character(parsed))
}

# Determine which column to use for date extraction.
# Priority: "Folder" (image folder name), then "Date" (from extraction
# scripts, e.g. "EF_7-10-24"), then "ProcessedFile" (CSV filename).
# The "Date" column uses hyphens (M-D-YY) which the regex expects,
# whereas "ProcessedFile" uses underscores from sanitized filenames.
if ("Folder" %in% colnames(merged_data)) {
  date_source_col <- "Folder"
  log_msg("Extracting dates from 'Folder' column")
} else if ("Date" %in% colnames(merged_data)) {
  date_source_col <- "Date"
  log_msg("Extracting dates from 'Date' column")
} else if ("ProcessedFile" %in% colnames(merged_data)) {
  date_source_col <- "ProcessedFile"
  log_msg("Extracting dates from 'ProcessedFile' column (Folder/Date not available)")
} else {
  log_msg("WARNING: No 'Folder', 'Date', or 'ProcessedFile' column found. Cannot extract dates.",
          level = "WARN")
  date_source_col <- NULL
}

if (!is.null(date_source_col)) {
  # Extract dates row by row
  raw_dates <- vapply(
    merged_data[[date_source_col]],
    extract_date_from_name,
    character(1),
    USE.NAMES = FALSE
  )

  merged_data$Acquisition_Date <- as.Date(raw_dates)

  # Report extraction results
  n_extracted <- sum(!is.na(merged_data$Acquisition_Date))
  n_failed <- sum(is.na(merged_data$Acquisition_Date))
  log_msg(paste0("Date extraction: ", n_extracted, " succeeded, ",
                  n_failed, " failed out of ", nrow(merged_data), " rows"))

  if (n_failed > 0) {
    failed_sources <- unique(merged_data[[date_source_col]][is.na(merged_data$Acquisition_Date)])
    log_msg(paste0("  Failed date extraction from: ",
                    paste(head(failed_sources, 5), collapse = ", "),
                    if (length(failed_sources) > 5) " ..." else ""),
            level = "WARN")
  }

  cleaning_log_entry(paste0("Extracted acquisition dates: ", n_extracted,
                             " ok, ", n_failed, " failed"))

  # ---- Validate dates within growing season -------------------------
  valid_dates <- merged_data$Acquisition_Date[!is.na(merged_data$Acquisition_Date)]
  out_of_range <- valid_dates[valid_dates < season_start | valid_dates > season_end]

  if (length(out_of_range) > 0) {
    unique_oor <- unique(out_of_range)
    log_msg(paste0("WARNING: ", length(out_of_range),
                    " observations with dates outside growing season ",
                    "(", season_start, " to ", season_end, "): ",
                    paste(unique_oor, collapse = ", ")),
            level = "WARN")
    cleaning_log_entry(paste0("", length(unique_oor),
                               " unique dates outside growing season window"))
  } else {
    log_msg("All extracted dates are within the growing season window")
    cleaning_log_entry("PASS: All dates within growing season")
  }
} else {
  # No date source column -- add NA placeholder
  merged_data$Acquisition_Date <- as.Date(NA)
  log_msg("Acquisition_Date set to NA (no source column available)", level = "WARN")
}


# =============================================================================
# 2. COMPUTE DAYS AFTER PLANTING (DAP)
# =============================================================================
# DAP = Acquisition_Date - Planting_Date
# Planting date depends on Location (SF or EF)

merged_data$DAP <- NA_real_

if ("Location" %in% colnames(merged_data) &&
    !all(is.na(merged_data$Acquisition_Date))) {

  for (loc in names(planting_dates)) {
    mask <- merged_data$Location == loc & !is.na(merged_data$Acquisition_Date)
    if (any(mask, na.rm = TRUE)) {
      merged_data$DAP[mask] <- as.numeric(
        merged_data$Acquisition_Date[mask] - planting_dates[[loc]]
      )
      n_loc <- sum(mask, na.rm = TRUE)
      dap_range <- range(merged_data$DAP[mask], na.rm = TRUE)
      log_msg(paste0("  ", loc, ": ", n_loc, " observations, DAP range: ",
                      dap_range[1], " to ", dap_range[2]))
    }
  }

  # Warn about negative DAP (acquisition before planting)
  neg_dap <- sum(merged_data$DAP < 0, na.rm = TRUE)
  if (neg_dap > 0) {
    log_msg(paste0("WARNING: ", neg_dap,
                    " observations have negative DAP (acquired before planting)"),
            level = "WARN")
  }

  cleaning_log_entry(paste0("Computed DAP for ",
                             sum(!is.na(merged_data$DAP)), " observations"))
} else {
  log_msg("WARNING: Cannot compute DAP (missing Location or Acquisition_Date)",
          level = "WARN")
}


# =============================================================================
# 3. MAP TIMEPOINT LABELS FROM FOLDER_IDS
# =============================================================================
# Folder_IDs.xlsx maps folder names to timepoint labels (e.g., TP01, TP02, ...).

merged_data$Timepoint <- NA_character_

folder_ids <- HARMONIZE_ENV$folder_ids

if (!is.null(folder_ids) && date_source_col %in% colnames(merged_data)) {

  # Identify the key columns in Folder_IDs.
  # Expected columns: one with folder names and one with timepoint labels.
  # Common column names: "Folder", "Folder_Name", "Timepoint", "TP", "Label"
  folder_col_candidates <- c("Folder", "Folder_Name", "folder", "folder_name")
  tp_col_candidates     <- c("Timepoint", "TP", "Label", "timepoint", "tp")

  folder_col <- intersect(folder_col_candidates, colnames(folder_ids))
  tp_col     <- intersect(tp_col_candidates, colnames(folder_ids))

  if (length(folder_col) > 0 && length(tp_col) > 0) {
    folder_col <- folder_col[1]
    tp_col     <- tp_col[1]

    # Filter folder_ids by Location + Platform to avoid cross-platform
    # mismatches. Folder names like "SF_7-1-24" appear in BOTH UAV and
    # Satellite rows with different Timepoint labels (e.g., UAV TP05 vs
    # Satellite TP01). Without filtering, the first match (UAV) always wins.
    has_platform_info <- "Location" %in% colnames(folder_ids) &&
                         "Platform" %in% colnames(folder_ids) &&
                         "Location" %in% colnames(merged_data) &&
                         "Platform" %in% colnames(merged_data)

    if (has_platform_info) {
      combos <- unique(merged_data[, c("Location", "Platform"), drop = FALSE])
      combos <- combos[complete.cases(combos), , drop = FALSE]

      for (ci in seq_len(nrow(combos))) {
        loc  <- combos$Location[ci]
        plat <- combos$Platform[ci]

        # Case-insensitive match: Folder_IDs.xlsx uses "Satellite" but
        # harmonized data uses "SATELLITE"
        fi_sub <- folder_ids[toupper(folder_ids$Location) == toupper(loc) &
                              toupper(folder_ids$Platform) == toupper(plat),
                              , drop = FALSE]

        if (nrow(fi_sub) == 0L) {
          log_msg(paste0("  No Folder_IDs for ", loc, "/", plat,
                          ". Falling back to location-only filter."),
                  level = "WARN")
          fi_sub <- folder_ids[toupper(folder_ids$Location) == toupper(loc),
                              , drop = FALSE]
        }
        if (nrow(fi_sub) == 0L) next

        tp_lookup_sub <- setNames(
          as.character(fi_sub[[tp_col]]),
          as.character(fi_sub[[folder_col]])
        )

        row_mask <- merged_data$Location == loc & merged_data$Platform == plat
        if (!any(row_mask)) next

        source_sub  <- as.character(merged_data[[date_source_col]][row_mask])
        matched_sub <- tp_lookup_sub[source_sub]

        # If no exact matches, try partial matching
        if (all(is.na(matched_sub))) {
          for (i in seq_along(source_sub)) {
            for (fn in names(tp_lookup_sub)) {
              if (!is.na(source_sub[i]) &&
                  grepl(fn, source_sub[i], fixed = TRUE)) {
                matched_sub[i] <- tp_lookup_sub[fn]
                break
              }
            }
          }
        }

        merged_data$Timepoint[row_mask] <- unname(matched_sub)
        n_sub <- sum(!is.na(matched_sub))
        log_msg(paste0("  ", loc, "_", plat, ": ", n_sub, " of ",
                        sum(row_mask), " rows mapped to timepoints"))
      }

    } else {
      # Fallback: no Platform column in folder_ids -- use global lookup
      log_msg("Platform column not found in Folder_IDs; using global lookup",
              level = "WARN")

      tp_lookup <- setNames(
        as.character(folder_ids[[tp_col]]),
        as.character(folder_ids[[folder_col]])
      )
      source_values <- as.character(merged_data[[date_source_col]])
      matched_tp <- tp_lookup[source_values]

      if (all(is.na(matched_tp))) {
        log_msg("No exact folder matches. Attempting partial matching...",
                level = "WARN")
        for (i in seq_along(source_values)) {
          for (fn in names(tp_lookup)) {
            if (!is.na(source_values[i]) &&
                grepl(fn, source_values[i], fixed = TRUE)) {
              matched_tp[i] <- tp_lookup[fn]
              break
            }
          }
        }
      }

      merged_data$Timepoint <- unname(matched_tp)
    }

    n_tp_matched <- sum(!is.na(merged_data$Timepoint))
    log_msg(paste0("Timepoint mapping: ", n_tp_matched, " of ", nrow(merged_data),
                    " rows matched"))
    cleaning_log_entry(paste0("Mapped timepoints for ", n_tp_matched, " rows"))

  } else {
    log_msg(paste0("WARNING: Folder_IDs.xlsx does not have expected columns. ",
                    "Found: ", paste(colnames(folder_ids), collapse = ", ")),
            level = "WARN")
  }
} else {
  log_msg("Timepoint mapping skipped (Folder_IDs not available)", level = "WARN")
}


# =============================================================================
# 4. ADD LAI MEASUREMENT DAP FROM REFERENCE TABLE
# =============================================================================
# LAI_DAP_reference.csv maps timepoints to the DAP at which LAI was measured.
# This is used to align spectral observation dates with LAI measurement dates.

lai_dap_ref <- HARMONIZE_ENV$lai_dap_ref

if (!is.null(lai_dap_ref)) {
  log_msg(paste0("LAI DAP reference columns: ",
                  paste(colnames(lai_dap_ref), collapse = ", ")))

  # Store LAI DAP reference in environment for downstream use
  # (it will be included in the output processed directory)
  HARMONIZE_ENV$lai_dap_ref <- lai_dap_ref

  cleaning_log_entry(paste0("LAI DAP reference loaded: ", nrow(lai_dap_ref),
                             " timepoint records"))
} else {
  log_msg("LAI DAP reference not available; skipping", level = "WARN")
}


# =============================================================================
# 5. ALIGN SPECTRAL OBSERVATIONS TO LAI TIMEPOINTS (NEAREST-NEIGHBOR)
# =============================================================================
# For each spectral observation (which has a DAP from its acquisition date),
# find the nearest LAI measurement timepoint within a tolerance window.
#
# This is needed for:
#   - Predicting LAI_TPx: we need the spectral data closest to when LAI_TPx
#     was actually measured
#   - Temporal analysis: knowing which spectral dates map to which LAI dates
#
# Strategy: nearest-neighbor on DAP with a configurable tolerance (default 5d).
#
# New columns added:
#   LAI_TP_Matched     -- e.g., "TP03" (the nearest LAI timepoint)
#   LAI_DAP            -- DAP of that LAI measurement
#   DAP_Difference     -- abs(spectral DAP - LAI DAP)
#   Alignment_Quality  -- "Excellent" (≤1d), "Good" (≤3d), "Fair" (≤tol)

tolerance <- CONFIG$data$temporal_alignment$spectral_to_lai_tolerance %||% 5L
excellent_max <- CONFIG$data$temporal_alignment$alignment_quality$excellent_max %||% 1L
good_max      <- CONFIG$data$temporal_alignment$alignment_quality$good_max %||% 3L

if (!is.null(lai_dap_ref) && !all(is.na(merged_data$DAP))) {

  log_msg(paste0("Spectral-to-LAI alignment: tolerance = ", tolerance, " DAP"))

  # Initialize new columns
  merged_data$LAI_TP_Matched    <- NA_character_
  merged_data$LAI_DAP           <- NA_real_
  merged_data$DAP_Difference    <- NA_real_
  merged_data$Alignment_Quality <- NA_character_

  # The LAI_DAP_reference has columns: Location, Platform, Timepoint, DAP, Growth_Stage
  # Filter to Platform == "LAI" rows (these are the LAI measurement dates)
  if ("Platform" %in% colnames(lai_dap_ref)) {
    lai_rows <- lai_dap_ref[lai_dap_ref$Platform == "LAI", , drop = FALSE]
  } else {
    lai_rows <- lai_dap_ref
  }

  if (nrow(lai_rows) == 0) {
    log_msg("WARNING: No LAI rows in LAI_DAP_reference. Skipping alignment.",
            level = "WARN")
  } else {
    # Process each location separately (LAI DAPs differ between SF and EF)
    for (loc in unique(lai_rows$Location)) {
      lai_loc <- lai_rows[lai_rows$Location == loc, , drop = FALSE]
      lai_daps <- lai_loc$DAP
      lai_tps  <- lai_loc$Timepoint
      names(lai_daps) <- lai_tps

      # Find rows in merged_data for this location with valid DAP
      row_mask <- merged_data$Location == loc & !is.na(merged_data$DAP)
      if (!any(row_mask)) next

      spectral_daps <- merged_data$DAP[row_mask]

      # Vectorized nearest-neighbor: for each spectral DAP, find closest LAI DAP
      for (i in which(row_mask)) {
        s_dap <- merged_data$DAP[i]
        dap_diffs <- abs(s_dap - lai_daps)
        min_diff <- min(dap_diffs)
        best_idx <- which.min(dap_diffs)

        if (min_diff <= tolerance) {
          merged_data$LAI_TP_Matched[i]    <- lai_tps[best_idx]
          merged_data$LAI_DAP[i]           <- lai_daps[best_idx]
          merged_data$DAP_Difference[i]    <- min_diff
          merged_data$Alignment_Quality[i] <- if (min_diff <= excellent_max) {
            "Excellent"
          } else if (min_diff <= good_max) {
            "Good"
          } else {
            "Fair"
          }
        }
        # If min_diff > tolerance, columns remain NA (no match)
      }
    }

    # --- Keep only the closest flight per LAI timepoint -----------------------
    # Multiple flights can fall within the ±5 DAP tolerance of the same LAI
    # measurement. We keep only the flight date with the smallest DAP_Difference
    # for each (Location, Platform, LAI_TP_Matched). Non-closest flights have
    # their LAI_TP_Matched set to NA, so an analysis that filters by LAI_TP_Matched
    # uses only the best temporal match, while one that filters by Timepoint
    # still sees all flights.

    matched_mask <- !is.na(merged_data$LAI_TP_Matched)
    if (any(matched_mask)) {
      n_before <- sum(matched_mask)

      # For each (Location, Platform, LAI_TP_Matched), find the DAP with
      # the smallest DAP_Difference. All plots on the same flight share
      # the same DAP and DAP_Difference, so we work at the flight level.
      matched_df <- merged_data[matched_mask,
                                 c("Location", "Platform", "LAI_TP_Matched",
                                   "DAP", "DAP_Difference"), drop = FALSE]
      matched_df$row_idx <- which(matched_mask)

      # Unique flight-level combos
      flight_keys <- unique(matched_df[, c("Location", "Platform",
                                            "LAI_TP_Matched", "DAP",
                                            "DAP_Difference"), drop = FALSE])

      # For each (Location, Platform, LAI_TP_Matched), keep the DAP with
      # the minimum DAP_Difference
      best_flights <- do.call(rbind, lapply(
        split(flight_keys,
              list(flight_keys$Location, flight_keys$Platform,
                   flight_keys$LAI_TP_Matched),
              drop = TRUE),
        function(sub) sub[which.min(sub$DAP_Difference), , drop = FALSE]
      ))

      # Build a set of (Location, Platform, LAI_TP_Matched, DAP) to keep
      keep_key <- paste(best_flights$Location, best_flights$Platform,
                         best_flights$LAI_TP_Matched, best_flights$DAP,
                         sep = "|")
      row_key  <- paste(merged_data$Location, merged_data$Platform,
                         merged_data$LAI_TP_Matched, merged_data$DAP,
                         sep = "|")

      not_best <- matched_mask & !(row_key %in% keep_key)
      if (any(not_best)) {
        merged_data$LAI_TP_Matched[not_best]    <- NA_character_
        merged_data$LAI_DAP[not_best]           <- NA_real_
        merged_data$DAP_Difference[not_best]    <- NA_real_
        merged_data$Alignment_Quality[not_best] <- NA_character_

        n_demoted <- sum(not_best)
        log_msg(paste0("  Closest-flight filter: kept ", n_before - n_demoted,
                        " of ", n_before, " matched observations (",
                        n_demoted, " from non-closest flights set to NA)"))
      } else {
        log_msg("  Closest-flight filter: all matched flights are unique per LAI timepoint")
      }
    }

    # --- Alignment summary ---
    n_matched   <- sum(!is.na(merged_data$LAI_TP_Matched))
    n_unmatched <- sum(is.na(merged_data$LAI_TP_Matched) & !is.na(merged_data$DAP))
    n_total_dap <- sum(!is.na(merged_data$DAP))

    log_msg(paste0("  Matched: ", n_matched, " / ", n_total_dap,
                    " spectral observations to LAI timepoints (",
                    sprintf("%.1f%%", n_matched / max(n_total_dap, 1) * 100), ")"))
    log_msg(paste0("  Unmatched: ", n_unmatched,
                    " (>", tolerance, " DAP from any LAI measurement)"))

    if (n_matched > 0) {
      quality_tab <- table(merged_data$Alignment_Quality[!is.na(merged_data$Alignment_Quality)])
      for (q in c("Excellent", "Good", "Fair")) {
        if (q %in% names(quality_tab)) {
          log_msg(paste0("    ", q, ": ", quality_tab[q],
                          " (", sprintf("%.1f%%", quality_tab[q] / n_matched * 100), ")"))
        }
      }
      mean_diff <- mean(merged_data$DAP_Difference, na.rm = TRUE)
      max_diff  <- max(merged_data$DAP_Difference, na.rm = TRUE)
      log_msg(paste0("  Mean DAP difference: ", sprintf("%.1f", mean_diff),
                      ", Max: ", max_diff))
    }

    cleaning_log_entry(paste0("Spectral-to-LAI alignment: ", n_matched, " matched, ",
                               n_unmatched, " unmatched (tolerance=", tolerance, "d)"))
  }

} else {
  log_msg("Spectral-to-LAI alignment skipped (no LAI reference or no DAP values)",
          level = "WARN")
}


# =============================================================================
# 6. SUMMARY LOGGING
# =============================================================================

# Unique dates per field/platform
if ("Location" %in% colnames(merged_data) &&
    "Platform" %in% colnames(merged_data)) {
  combos <- unique(merged_data[, c("Location", "Platform"), drop = FALSE])
  combos <- combos[complete.cases(combos), , drop = FALSE]

  for (i in seq_len(nrow(combos))) {
    loc  <- combos$Location[i]
    plat <- combos$Platform[i]
    mask <- merged_data$Location == loc & merged_data$Platform == plat
    sub  <- merged_data[mask, , drop = FALSE]

    n_unique_dates <- length(unique(sub$Acquisition_Date[!is.na(sub$Acquisition_Date)]))
    dap_vals <- sub$DAP[!is.na(sub$DAP)]

    if (length(dap_vals) > 0) {
      log_msg(paste0("  ", loc, "_", plat, ": ",
                      n_unique_dates, " unique dates, ",
                      "DAP range ", min(dap_vals), "-", max(dap_vals),
                      " (", nrow(sub), " observations)"))
    } else {
      log_msg(paste0("  ", loc, "_", plat, ": ",
                      n_unique_dates, " unique dates, DAP not computed (",
                      nrow(sub), " observations)"))
    }
  }
}


# =============================================================================
# 7. UPDATE HARMONIZE_ENV
# =============================================================================

HARMONIZE_ENV$merged_data <- merged_data

log_msg(paste0("Updated merged_data: ", nrow(merged_data), " rows x ",
                ncol(merged_data), " cols"))

step_elapsed <- as.numeric(difftime(Sys.time(), step_start, units = "secs"))
log_msg(paste0("=== 01b complete: ", format_duration(step_elapsed), " ==="))

###############################################################################
# END OF 01b_temporal_mapping.R
###############################################################################
