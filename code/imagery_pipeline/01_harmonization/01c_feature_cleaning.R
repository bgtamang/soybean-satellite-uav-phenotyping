###############################################################################
#                                                                             #
#   01c_feature_cleaning.R                                                    #
#   Soybean Remote Sensing Pipeline -- Data Harmonization Stage               #
#                                                                             #
#   Purpose:                                                                  #
#     Clean feature columns for downstream modeling. Removes non-modeling     #
#     columns (QC metrics, ambiguous statistics), retains only the 7          #
#     desired summary statistics per feature, removes columns with            #
#     excessive missingness or zero variance, and caps extreme CV values.     #
#                                                                             #
#   Cleaning Steps:                                                           #
#     1. Remove Sum_per_m2 columns                                            #
#     2. Remove Pixels_Removed_Pct columns (QC only)                          #
#     3. Remove PixelCount columns (metadata only)                            #
#     4. Keep only the 7 statistics: Mean, Median, SD, P10, P25, P75, P90     #
#     5. Remove columns with >50% missing values                              #
#     6. Remove zero-variance columns (pre-split data QC)                     #
#     7. Cap extreme CV values                                                #
#                                                                             #
#   Inputs (from HARMONIZE_ENV):                                              #
#     - HARMONIZE_ENV$merged_data                                             #
#                                                                             #
#   Outputs (updates HARMONIZE_ENV):                                          #
#     - HARMONIZE_ENV$merged_data with cleaned feature columns                #
#                                                                             #
#   Dependencies:                                                             #
#     - config/config.R (CONFIG$data$statistics_used,                         #
#                         CONFIG$preprocessing$missing_threshold,             #
#                         CONFIG$data$metadata_cols)                          #
#     - R/utils_common.R (log_msg, format_duration)                           #
#     - R/utils_data.R (identify_feature_cols)                                #
#     - dplyr                                                                 #
#                                                                             #
#   Author:  Bishal G. Tamang                                                 #
#                                                                             #
###############################################################################

log_msg("=== 01c: Feature Cleaning ===")
step_start <- Sys.time()

suppressPackageStartupMessages({
  library(dplyr)
})

# ---- Validate inputs -------------------------------------------------------
if (!exists("HARMONIZE_ENV") || is.null(HARMONIZE_ENV$merged_data)) {
  stop("01c: HARMONIZE_ENV$merged_data not found. Run 01a/01b first.",
       call. = FALSE)
}

merged_data <- HARMONIZE_ENV$merged_data
cols_initial <- colnames(merged_data)
n_cols_initial <- length(cols_initial)

log_msg(paste0("Starting feature cleaning: ", nrow(merged_data), " rows x ",
                n_cols_initial, " cols"))

# Track all removed columns and reasons for the cleaning log
removal_log <- data.frame(
  column  = character(),
  reason  = character(),
  stringsAsFactors = FALSE
)

add_removal <- function(col_names, reason) {
  if (length(col_names) > 0) {
    removal_log <<- rbind(removal_log, data.frame(
      column = col_names,
      reason = reason,
      stringsAsFactors = FALSE
    ))
  }
}


# =============================================================================
# STEP 1: Remove Sum_per_m2 columns
# =============================================================================
# Sum_per_m2 has unclear physical meaning for reflectance data: summing
# reflectance values per square meter does not yield a physically
# interpretable quantity, so these columns, if present, are not used as
# modeling features.

sum_per_m2_cols <- grep("Sum_per_m2", colnames(merged_data), value = TRUE)

if (length(sum_per_m2_cols) > 0) {
  merged_data <- merged_data[, !colnames(merged_data) %in% sum_per_m2_cols,
                              drop = FALSE]
  add_removal(sum_per_m2_cols, "Sum_per_m2 unclear physical meaning")
  log_msg(paste0("Removed ", length(sum_per_m2_cols),
                  " Sum_per_m2 columns"))
} else {
  log_msg("No Sum_per_m2 columns found (already clean)")
}


# =============================================================================
# STEP 2: Remove Pixels_Removed_Pct columns
# =============================================================================
# Pixels_Removed_Pct is a QC metric from the extraction stage (percentage of
# pixels masked as outliers). It is not a spectral feature and should not be
# used as a model predictor.

pix_removed_cols <- grep("Pixels_Removed_Pct", colnames(merged_data),
                          value = TRUE)

if (length(pix_removed_cols) > 0) {
  merged_data <- merged_data[, !colnames(merged_data) %in% pix_removed_cols,
                              drop = FALSE]
  add_removal(pix_removed_cols, "QC metric, not a modeling feature")
  log_msg(paste0("Removed ", length(pix_removed_cols),
                  " Pixels_Removed_Pct columns"))
} else {
  log_msg("No Pixels_Removed_Pct columns found")
}


# =============================================================================
# STEP 3: Remove PixelCount columns
# =============================================================================
# PixelCount records how many pixels contributed to the summary statistics
# for each plot. This is metadata, not a spectral feature.

pixel_count_cols <- grep("PixelCount", colnames(merged_data), value = TRUE)

if (length(pixel_count_cols) > 0) {
  merged_data <- merged_data[, !colnames(merged_data) %in% pixel_count_cols,
                              drop = FALSE]
  add_removal(pixel_count_cols, "Metadata (pixel count), not a feature")
  log_msg(paste0("Removed ", length(pixel_count_cols),
                  " PixelCount columns"))
} else {
  log_msg("No PixelCount columns found")
}


# =============================================================================
# STEP 4: Keep only the 7 desired statistics per feature
# =============================================================================
# The extraction stage produces many summary statistics per spectral band/VI:
#   Mean, Median, SD, CV, Min, Max, Range, Skewness, Kurtosis,
#   P10, P25, P75, P90, IQR
#
# For modeling, we retain only the 7 statistics listed in
# CONFIG$data$statistics_used: Mean, Median, SD, P10, P25, P75, P90
#
# These capture central tendency (Mean, Median), spread (SD) and
# distributional tails (P10, P25, P75, P90), which correlate with
# within-plot spectral variability.

desired_stats <- CONFIG$data$statistics_used
if (is.null(desired_stats) || length(desired_stats) == 0) {
  log_msg("WARNING: CONFIG$data$statistics_used is empty. Keeping all statistics.",
          level = "WARN")
} else {
  log_msg(paste0("Desired statistics: ", paste(desired_stats, collapse = ", ")))

  # Identify feature columns (non-metadata)
  metadata_cols <- CONFIG$data$metadata_cols
  all_current_cols <- colnames(merged_data)
  feature_cols <- setdiff(all_current_cols, metadata_cols)

  # Statistics we want to remove (extracted stats NOT in the desired set)
  # These are the suffixes that appear in column names after the feature name
  all_extraction_stats <- CONFIG$extraction$statistics
  if (!is.null(all_extraction_stats)) {
    unwanted_stats <- setdiff(all_extraction_stats, desired_stats)
    # Also remove Sum_per_m2, Pixels_Removed_Pct, PixelCount which were
    # already handled above -- this catches any remaining variants
    unwanted_stats <- c(unwanted_stats, "Sum_per_m2", "Pixels_Removed_Pct",
                        "PixelCount")
  } else {
    # If extraction stats not defined, use known unwanted suffixes
    unwanted_stats <- c("SD", "CV", "Min", "Max", "Range",
                        "Skewness", "Kurtosis", "IQR",
                        "Sum_per_m2", "Pixels_Removed_Pct", "PixelCount")
  }

  # Build a regex pattern matching feature columns ending with unwanted stats.
  # Feature columns follow patterns like: {Index}_{Platform}_{Stat}
  # or {Band}_{Stat}. The statistic is always the last underscore-separated
  # token.
  cols_to_remove_step4 <- character(0)

  for (stat in unwanted_stats) {
    # Match columns ending with _Stat (anchored at end of string)
    pattern <- paste0("_", stat, "$")
    matches <- grep(pattern, feature_cols, value = TRUE)
    cols_to_remove_step4 <- c(cols_to_remove_step4, matches)
  }

  cols_to_remove_step4 <- unique(cols_to_remove_step4)

  if (length(cols_to_remove_step4) > 0) {
    merged_data <- merged_data[,
                    !colnames(merged_data) %in% cols_to_remove_step4,
                    drop = FALSE]
    add_removal(cols_to_remove_step4,
                paste0("Unwanted statistic (keeping only: ",
                       paste(desired_stats, collapse = ", "), ")"))
    log_msg(paste0("Removed ", length(cols_to_remove_step4),
                    " columns with non-desired statistics"))
  } else {
    log_msg("No unwanted statistic columns found to remove")
  }
}


# =============================================================================
# STEP 5: Remove columns with >50% missing values
# =============================================================================
# Features with excessive missingness are unreliable for modeling.
# The threshold comes from CONFIG$preprocessing$missing_threshold (default 0.50).

missing_threshold <- CONFIG$preprocessing$missing_threshold
if (is.null(missing_threshold)) missing_threshold <- 0.50

log_msg(paste0("Missing value threshold: ", missing_threshold * 100, "%"))

# Operate only on feature (numeric) columns, not metadata
metadata_cols_current <- intersect(CONFIG$data$metadata_cols, colnames(merged_data))
feature_cols_current <- setdiff(colnames(merged_data), metadata_cols_current)

# Calculate missing fraction for each feature column
missing_fracs <- vapply(feature_cols_current, function(col) {
  if (is.numeric(merged_data[[col]])) {
    sum(is.na(merged_data[[col]])) / nrow(merged_data)
  } else {
    # Non-numeric columns are not features; skip
    NA_real_
  }
}, numeric(1))

# Identify high-missing feature columns (numeric only)
high_missing_cols <- names(missing_fracs[!is.na(missing_fracs) &
                                          missing_fracs > missing_threshold])

if (length(high_missing_cols) > 0) {
  merged_data <- merged_data[, !colnames(merged_data) %in% high_missing_cols,
                              drop = FALSE]
  add_removal(high_missing_cols,
              paste0(">", missing_threshold * 100, "% missing values"))
  log_msg(paste0("Removed ", length(high_missing_cols),
                  " columns with >", missing_threshold * 100, "% missing"))

  # Log the worst offenders
  worst <- sort(missing_fracs[high_missing_cols], decreasing = TRUE)
  for (nm in head(names(worst), 5)) {
    log_msg(paste0("  ", nm, ": ", round(worst[nm] * 100, 1), "% missing"))
  }
} else {
  log_msg("No columns exceed the missing value threshold")
}


# =============================================================================
# STEP 6: Remove zero-variance columns (pre-split data QC)
# =============================================================================
# This is a data-quality check, NOT a feature-selection step. Columns where
# every observation has the same value (or all NA) carry no information and
# can cause numerical issues in downstream models.
#
# Note: The formal near-zero-variance filter (caret-style, training-set-only)
# is applied later inside the train/test split loop (utils_preprocessing.R).
# This step only removes the constant (degenerate) columns before that point.

feature_cols_current <- setdiff(colnames(merged_data),
                                 intersect(CONFIG$data$metadata_cols,
                                           colnames(merged_data)))

zero_var_cols <- character(0)
for (col in feature_cols_current) {
  vals <- merged_data[[col]]
  if (!is.numeric(vals)) next

  unique_vals <- unique(vals[!is.na(vals)])
  if (length(unique_vals) <= 1) {
    zero_var_cols <- c(zero_var_cols, col)
  }
}

if (length(zero_var_cols) > 0) {
  merged_data <- merged_data[, !colnames(merged_data) %in% zero_var_cols,
                              drop = FALSE]
  add_removal(zero_var_cols, "Zero variance (all values identical)")
  log_msg(paste0("Removed ", length(zero_var_cols),
                  " zero-variance columns"))
} else {
  log_msg("No zero-variance columns found")
}


# =============================================================================
# STEP 7: Cap extreme CV values
# =============================================================================
# The Coefficient of Variation (CV = SD / |Mean|) can produce
# extreme or infinite values when the mean is near zero. This is common for
# vegetation indices that cross zero (e.g., NDVI in bare soil, NDWI).
#
# Strategy: For any remaining CV columns (if they survived previous filtering),
# check for near-zero mean producing extreme values. Cap CV at +/-100 or
# set to NA if the value is Inf/-Inf/NaN.
#
# NOTE: CV columns should have been removed in Step 4 if they are not in
# statistics_used. This step is a safety net for any CV columns that
# remain (e.g., if statistics_used was misconfigured or CV was in the
# metadata).

cv_cols <- grep("_CV$|_CV_", colnames(merged_data), value = TRUE)

if (length(cv_cols) > 0) {
  log_msg(paste0("Found ", length(cv_cols),
                  " CV columns remaining; applying caps"))

  cv_cap <- 100  # Cap at +/-100%

  for (col in cv_cols) {
    vals <- merged_data[[col]]
    if (!is.numeric(vals)) next

    # Count problematic values before capping
    n_inf  <- sum(is.infinite(vals), na.rm = FALSE)
    n_nan  <- sum(is.nan(vals), na.rm = FALSE)
    n_extreme <- sum(abs(vals) > cv_cap, na.rm = TRUE)

    # Replace Inf / -Inf / NaN with NA
    merged_data[[col]][is.infinite(vals) | is.nan(vals)] <- NA_real_

    # Cap remaining values at +/- cv_cap
    vals_updated <- merged_data[[col]]
    merged_data[[col]][!is.na(vals_updated) & vals_updated > cv_cap] <- cv_cap
    merged_data[[col]][!is.na(vals_updated) & vals_updated < -cv_cap] <- -cv_cap

    if (n_inf + n_nan + n_extreme > 0) {
      log_msg(paste0("  ", col, " -- ",
                      n_inf, " Inf, ", n_nan, " NaN, ",
                      n_extreme, " extreme values capped at +/-", cv_cap))
    }
  }

  cleaning_log_entry(paste0("Capped ", length(cv_cols),
                             " CV columns at +/-", cv_cap))
} else {
  log_msg("No CV columns remain (removed in Step 4 or not present)")
  cleaning_log_entry("No CV columns to cap (already removed)")
}


# =============================================================================
# SUMMARY
# =============================================================================

cols_final <- colnames(merged_data)
n_cols_final <- length(cols_final)
n_cols_removed <- n_cols_initial - n_cols_final

log_msg(paste0("Feature cleaning complete:"))
log_msg(paste0("  Columns before: ", n_cols_initial))
log_msg(paste0("  Columns after:  ", n_cols_final))
log_msg(paste0("  Columns removed: ", n_cols_removed))

# Summarize removals by reason
if (nrow(removal_log) > 0) {
  reason_counts <- table(removal_log$reason)
  for (r in names(reason_counts)) {
    log_msg(paste0("    ", reason_counts[r], " -- ", r))
  }
}

cleaning_log_entry(paste0("Feature cleaning: ", n_cols_initial, " -> ",
                           n_cols_final, " columns (",
                           n_cols_removed, " removed)"))

# Store removal log for output
HARMONIZE_ENV$removal_log <- removal_log
HARMONIZE_ENV$merged_data <- merged_data

step_elapsed <- as.numeric(difftime(Sys.time(), step_start, units = "secs"))
log_msg(paste0("=== 01c complete: ", format_duration(step_elapsed), " ==="))

###############################################################################
# END OF 01c_feature_cleaning.R
###############################################################################
