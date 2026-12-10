###############################################################################
#                                                                             #
#   01f_create_combined.R                                                     #
#   Soybean Remote Sensing Pipeline -- Data Harmonization Stage               #
#                                                                             #
#   Purpose:                                                                  #
#     Create combined-platform datasets (SF_COMBINED, EF_COMBINED) by         #
#     merging UAV and Satellite harmonized CSVs side-by-side on               #
#     Plot_ID + LAI_TP_Matched.  UAV features are prefixed with "UAV_",       #
#     Satellite features with "SAT_", enabling data-level fusion modeling.    #
#                                                                             #
#   Merge strategy:                                                           #
#     Inner join on Plot_ID + LAI_TP_Matched.  LAI_TP_Matched is the          #
#     DAP-aligned LAI measurement timepoint (from 01b_temporal_mapping.R,     #
#     using nearest-neighbor matching within a 5-day tolerance).  This        #
#     ensures UAV and Satellite observations are paired only when both        #
#     were acquired near the same LAI measurement date.  If a plot has        #
#     multiple observations aligned to the same LAI timepoint, the one        #
#     with the smallest DAP_Difference is kept.                               #
#                                                                             #
#   Inputs (from data/processed/, written by 01e):                            #
#     - {Location}_UAV_harmonized.csv                                         #
#     - {Location}_SATELLITE_harmonized.csv                                   #
#                                                                             #
#   Outputs (to data/processed/):                                             #
#     - SF_COMBINED_harmonized.csv                                            #
#     - EF_COMBINED_harmonized.csv                                            #
#                                                                             #
#   Dependencies:                                                             #
#     - config/config.R (CONFIG)                                              #
#     - R/utils_common.R (log_msg, ensure_dir, format_duration)               #
#     - R/utils_data.R  (identify_feature_cols)                               #
#     - readr                                                                 #
#                                                                             #
#   Author:  Bishal G. Tamang                                                 #
#                                                                             #
###############################################################################

log_msg("=== 01f: Create Combined-Platform Datasets ===")
step_start <- Sys.time()

suppressPackageStartupMessages({
  library(readr)
})

output_dir <- CONFIG$paths$data_processed

# Merge keys -- observations are matched on these columns.
# LAI_TP_Matched is the DAP-aligned LAI measurement timepoint assigned by
# 01b_temporal_mapping.R via nearest-neighbor matching within a 5-day
# tolerance.  Using this instead of the raw Timepoint column (per-platform
# folder numbering) ensures UAV and Satellite observations are paired only
# when they are both temporally aligned to the SAME LAI measurement date.
merge_keys <- c("Plot_ID", "LAI_TP_Matched")

# Shared metadata columns: appear once in the combined dataset (not prefixed).
# These are identical for a given Plot_ID across both platforms.
# Note: Timepoint is NOT shared because it is per-platform sequential
# numbering (UAV TP01 != Satellite TP01 in terms of acquisition date).
shared_metadata <- c(
  "Plot_ID", "Ortho_ID", "BC3_ID", "Loc_ID",
  "Location", "Line", "Leaf_type", "Spacing",
  "yield", "peak_lai", paste0("LAI_TP", sprintf("%02d", 1:10)),
  "Is_Check", "Growth_Stage", "LAI_TP_Matched"
)

# Per-platform metadata: kept with platform prefix to avoid collision.
# Timepoint is per-platform (folder numbering differs between UAV and Satellite).
per_platform_meta <- c("DAP", "Acquisition_Date", "DAP_Difference",
                        "Alignment_Quality", "Date", "Source_TIF",
                        "ProcessedFile", "Timepoint", "LAI_DAP")

locations <- CONFIG$data$locations  # c("SF", "EF")


# =============================================================================
# HELPER: De-duplicate to one row per Plot_ID + LAI_TP_Matched
# =============================================================================
# When multiple observations exist for the same plot at the same LAI timepoint
# (e.g., multiple acquisition passes), keep the one with the smallest
# DAP_Difference (best temporal alignment to LAI measurement).

dedup_best_alignment <- function(df, merge_keys, platform_label,
                                  log_file = NULL) {
  if (!"DAP_Difference" %in% colnames(df)) {
    # No alignment quality info; keep first occurrence
    df <- df[!duplicated(df[, merge_keys, drop = FALSE]), ]
    return(df)
  }

  # Sort by merge keys + DAP_Difference ascending (best first)
  sort_cols <- c(merge_keys, "DAP_Difference")
  sort_cols <- intersect(sort_cols, colnames(df))
  df <- df[do.call(order, df[, sort_cols, drop = FALSE]), ]
  n_before <- nrow(df)
  df <- df[!duplicated(df[, merge_keys, drop = FALSE]), ]
  n_after <- nrow(df)

  if (n_before > n_after) {
    log_msg(paste0("    Dedup ", platform_label, ": ",
                    n_before, " -> ", n_after,
                    " (removed ", n_before - n_after, " duplicate rows)"))
  }
  df
}


# =============================================================================
# MAIN LOOP: Create combined dataset for each location
# =============================================================================

for (loc in locations) {

  log_msg(paste0("  --- ", loc, "_COMBINED ---"))

  # ---- 1. Read UAV and Satellite harmonized CSVs ---------------------------
  uav_file <- file.path(output_dir, paste0(loc, "_UAV_harmonized.csv"))
  sat_file <- file.path(output_dir, paste0(loc, "_SATELLITE_harmonized.csv"))

  if (!file.exists(uav_file)) {
    log_msg(paste0("  WARNING: UAV file not found: ", uav_file,
                    ". Skipping ", loc, "_COMBINED."), level = "WARN")
    next
  }
  if (!file.exists(sat_file)) {
    log_msg(paste0("  WARNING: Satellite file not found: ", sat_file,
                    ". Skipping ", loc, "_COMBINED."), level = "WARN")
    next
  }

  uav_data <- tryCatch(
    readr::read_csv(uav_file, show_col_types = FALSE),
    error = function(e) {
      log_msg(paste0("  ERROR reading ", uav_file, ": ", e$message),
              level = "ERROR")
      NULL
    }
  )
  sat_data <- tryCatch(
    readr::read_csv(sat_file, show_col_types = FALSE),
    error = function(e) {
      log_msg(paste0("  ERROR reading ", sat_file, ": ", e$message),
              level = "ERROR")
      NULL
    }
  )

  if (is.null(uav_data) || is.null(sat_data)) next

  # Convert tibbles to data.frames for consistent indexing
  uav_data <- as.data.frame(uav_data)
  sat_data <- as.data.frame(sat_data)

  # Drop junk columns (e.g., "...25", "...142") created by trailing CSV commas
  uav_junk <- grep("^\\.{3}\\d+$", colnames(uav_data), value = TRUE)
  sat_junk <- grep("^\\.{3}\\d+$", colnames(sat_data), value = TRUE)
  if (length(uav_junk) > 0) {
    uav_data <- uav_data[, !colnames(uav_data) %in% uav_junk, drop = FALSE]
    log_msg(paste0("    Dropped ", length(uav_junk), " junk columns from UAV"))
  }
  if (length(sat_junk) > 0) {
    sat_data <- sat_data[, !colnames(sat_data) %in% sat_junk, drop = FALSE]
    log_msg(paste0("    Dropped ", length(sat_junk), " junk columns from SAT"))
  }

  log_msg(paste0("    UAV loaded: ", nrow(uav_data), " rows x ",
                  ncol(uav_data), " cols"))
  log_msg(paste0("    SAT loaded: ", nrow(sat_data), " rows x ",
                  ncol(sat_data), " cols"))

  # ---- 2. Validate merge keys exist ---------------------------------------
  for (key in merge_keys) {
    if (!key %in% colnames(uav_data))
      stop("01f: '", key, "' column missing from UAV data for ", loc,
           call. = FALSE)
    if (!key %in% colnames(sat_data))
      stop("01f: '", key, "' column missing from Satellite data for ", loc,
           call. = FALSE)
  }

  # ---- 3. De-duplicate to one row per Plot_ID + LAI_TP_Matched -------------
  uav_data <- dedup_best_alignment(uav_data, merge_keys, "UAV")
  sat_data <- dedup_best_alignment(sat_data, merge_keys, "SAT")

  # ---- 3b. Drop rows with NA LAI_TP_Matched (unaligned observations) ------
  # These are spectral observations that don't fall within 5-day DAP of any
  # LAI measurement date, so they can't be paired across platforms.
  uav_na <- is.na(uav_data[["LAI_TP_Matched"]]) |
            (uav_data[["LAI_TP_Matched"]] == "")
  sat_na <- is.na(sat_data[["LAI_TP_Matched"]]) |
            (sat_data[["LAI_TP_Matched"]] == "")
  if (any(uav_na)) {
    log_msg(paste0("    UAV: dropping ", sum(uav_na),
                    " rows with no LAI_TP_Matched (unaligned)"))
    uav_data <- uav_data[!uav_na, , drop = FALSE]
  }
  if (any(sat_na)) {
    log_msg(paste0("    SAT: dropping ", sum(sat_na),
                    " rows with no LAI_TP_Matched (unaligned)"))
    sat_data <- sat_data[!sat_na, , drop = FALSE]
  }

  # ---- 4. Identify feature columns for each platform ----------------------
  uav_feature_cols <- identify_feature_cols(uav_data, CONFIG)
  sat_feature_cols <- identify_feature_cols(sat_data, CONFIG)

  log_msg(paste0("    UAV features: ", length(uav_feature_cols)))
  log_msg(paste0("    SAT features: ", length(sat_feature_cols)))

  # ---- 5. Prefix feature columns with platform label ----------------------
  uav_renamed <- uav_data
  sat_renamed <- sat_data

  # Prefix UAV features
  uav_col_idx <- match(uav_feature_cols, colnames(uav_renamed))
  uav_col_idx <- uav_col_idx[!is.na(uav_col_idx)]
  colnames(uav_renamed)[uav_col_idx] <-
    paste0("UAV_", colnames(uav_renamed)[uav_col_idx])

  # Prefix SAT features
  sat_col_idx <- match(sat_feature_cols, colnames(sat_renamed))
  sat_col_idx <- sat_col_idx[!is.na(sat_col_idx)]
  colnames(sat_renamed)[sat_col_idx] <-
    paste0("SAT_", colnames(sat_renamed)[sat_col_idx])

  # ---- 6. Prefix per-platform metadata ------------------------------------
  for (meta_col in per_platform_meta) {
    if (meta_col %in% colnames(uav_renamed)) {
      colnames(uav_renamed)[colnames(uav_renamed) == meta_col] <-
        paste0("UAV_", meta_col)
    }
    if (meta_col %in% colnames(sat_renamed)) {
      colnames(sat_renamed)[colnames(sat_renamed) == meta_col] <-
        paste0("SAT_", meta_col)
    }
  }

  # ---- 7. Select columns for merge ----------------------------------------
  # From UAV: merge keys + shared metadata + all UAV_ prefixed columns
  uav_shared_present <- intersect(shared_metadata, colnames(uav_renamed))
  uav_prefixed <- grep("^UAV_", colnames(uav_renamed), value = TRUE)
  uav_keep <- unique(c(merge_keys, uav_shared_present, uav_prefixed))
  uav_for_merge <- uav_renamed[, intersect(uav_keep, colnames(uav_renamed)),
                                 drop = FALSE]

  # From SAT: merge keys + all SAT_ prefixed columns
  # (shared metadata comes from UAV side to avoid duplication)
  sat_prefixed <- grep("^SAT_", colnames(sat_renamed), value = TRUE)
  sat_keep <- unique(c(merge_keys, sat_prefixed))
  sat_for_merge <- sat_renamed[, intersect(sat_keep, colnames(sat_renamed)),
                                 drop = FALSE]

  # ---- 8. Inner join on Plot_ID + LAI_TP_Matched ---------------------------
  combined <- merge(uav_for_merge, sat_for_merge,
                    by = merge_keys, all = FALSE)

  if (nrow(combined) == 0) {
    log_msg(paste0("  WARNING: Zero rows after merge for ", loc,
                    "_COMBINED. No matching Plot_ID + LAI_TP_Matched ",
                    "between UAV and Satellite data."), level = "WARN")
    if (exists("HARMONIZE_ENV") && !is.null(HARMONIZE_ENV$dataset_dims)) {
      HARMONIZE_ENV$dataset_dims[[paste0(loc, "_COMBINED")]] <-
        c(rows = 0L, cols = 0L)
    }
    next
  }

  # ---- 9. Compute Cross_Platform_DAP_Diff ----------------------------------
  if ("UAV_DAP" %in% colnames(combined) &&
      "SAT_DAP" %in% colnames(combined)) {
    combined$Cross_Platform_DAP_Diff <- abs(
      as.numeric(combined$UAV_DAP) - as.numeric(combined$SAT_DAP))
  }

  # ---- 10. Set Platform = "COMBINED" ---------------------------------------
  combined$Platform <- "COMBINED"

  # ---- 11. Log summary statistics ------------------------------------------
  n_combined    <- nrow(combined)
  n_uav_orig   <- nrow(uav_data)
  n_sat_orig   <- nrow(sat_data)
  n_uav_feats  <- sum(grepl("^UAV_", colnames(combined)))
  n_sat_feats  <- sum(grepl("^SAT_", colnames(combined)))

  log_msg(paste0("    Combined: ", n_combined, " rows x ",
                  ncol(combined), " cols"))
  log_msg(paste0("    Features: ", n_uav_feats, " UAV + ",
                  n_sat_feats, " SAT = ",
                  n_uav_feats + n_sat_feats, " total"))
  log_msg(paste0("    Merge retained: ",
                  sprintf("%.1f%%", n_combined / n_uav_orig * 100),
                  " of UAV rows, ",
                  sprintf("%.1f%%", n_combined / n_sat_orig * 100),
                  " of SAT rows"))

  # Log unique plots and LAI timepoints
  n_plots <- length(unique(combined$Plot_ID))
  n_tps   <- length(unique(combined$LAI_TP_Matched))
  log_msg(paste0("    Unique plots: ", n_plots,
                  " | LAI timepoints matched: ", n_tps))

  # Log cross-platform DAP difference statistics
  if ("Cross_Platform_DAP_Diff" %in% colnames(combined)) {
    dap_diffs <- combined$Cross_Platform_DAP_Diff[
      !is.na(combined$Cross_Platform_DAP_Diff)]
    if (length(dap_diffs) > 0) {
      log_msg(paste0("    Cross-platform DAP diff: mean=",
                      sprintf("%.1f", mean(dap_diffs)),
                      ", median=", sprintf("%.1f", median(dap_diffs)),
                      ", max=", max(dap_diffs), " days"))
    }
  }

  # ---- 12. Check no feature name collisions --------------------------------
  all_prefixed <- grep("^(UAV_|SAT_)", colnames(combined), value = TRUE)
  if (any(duplicated(all_prefixed))) {
    dup_cols <- all_prefixed[duplicated(all_prefixed)]
    log_msg(paste0("  WARNING: Duplicate columns detected: ",
                    paste(dup_cols, collapse = ", ")), level = "WARN")
  }

  # ---- 13. Write CSV -------------------------------------------------------
  ds_name  <- paste0(loc, "_COMBINED")
  out_file <- file.path(output_dir, paste0(ds_name, "_harmonized.csv"))

  tryCatch({
    readr::write_csv(combined, out_file)
    log_msg(paste0("  Wrote: ", basename(out_file),
                    " (", nrow(combined), " rows x ",
                    ncol(combined), " cols)"))
  }, error = function(e) {
    log_msg(paste0("  ERROR writing ", basename(out_file), ": ", e$message),
            level = "ERROR")
  })

  # ---- 14. Update dataset_dims for cleaning log ----------------------------
  if (exists("HARMONIZE_ENV") && !is.null(HARMONIZE_ENV$dataset_dims)) {
    HARMONIZE_ENV$dataset_dims[[ds_name]] <-
      c(rows = nrow(combined), cols = ncol(combined))
  }
}

step_elapsed <- as.numeric(difftime(Sys.time(), step_start, units = "secs"))
log_msg(paste0("=== 01f complete: ", format_duration(step_elapsed), " ==="))

###############################################################################
# END OF 01f_create_combined.R
###############################################################################
