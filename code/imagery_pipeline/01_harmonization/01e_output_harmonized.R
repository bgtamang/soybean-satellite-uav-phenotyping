###############################################################################
#                                                                             #
#   01e_output_harmonized.R                                                   #
#   Soybean Remote Sensing Pipeline -- Data Harmonization Stage               #
#                                                                             #
#   Purpose:                                                                  #
#     Write final harmonized datasets to CSV files in data/processed/,        #
#     split by Location x Platform. Also produces a data dictionary,          #
#     a copy of the LAI DAP reference, and a cleaning log summarizing all     #
#     transformations applied during harmonization.                           #
#                                                                             #
#   Outputs (to data/processed/):                                             #
#     - SF_UAV_harmonized.csv                                                 #
#     - SF_SATELLITE_harmonized.csv                                           #
#     - EF_UAV_harmonized.csv                                                 #
#     - EF_SATELLITE_harmonized.csv                                           #
#     - LAI_DAP_reference.csv                                                 #
#     - data_dictionary.csv                                                   #
#     - cleaning_log.txt                                                      #
#                                                                             #
#   Inputs (from HARMONIZE_ENV):                                              #
#     - HARMONIZE_ENV$merged_data                                             #
#     - HARMONIZE_ENV$lai_dap_ref                                             #
#     - HARMONIZE_ENV$removal_log                                             #
#     - CLEANING_LOG (character vector)                                       #
#                                                                             #
#   Dependencies:                                                             #
#     - config/config.R (CONFIG$paths$data_processed,                         #
#                         CONFIG$data$datasets,                               #
#                         CONFIG$data$metadata_cols)                          #
#     - R/utils_common.R (log_msg, ensure_dir, format_duration)               #
#     - readr                                                                 #
#                                                                             #
#   Author:  Bishal G. Tamang                                                 #
#                                                                             #
###############################################################################

log_msg("=== 01e: Output Harmonized Data ===")
step_start <- Sys.time()

suppressPackageStartupMessages({
  library(readr)
})

# ---- Validate inputs -------------------------------------------------------
if (!exists("HARMONIZE_ENV") || is.null(HARMONIZE_ENV$merged_data)) {
  stop("01e: HARMONIZE_ENV$merged_data not found. Run 01a-01d first.",
       call. = FALSE)
}

merged_data <- HARMONIZE_ENV$merged_data
output_dir  <- CONFIG$paths$data_processed

# Ensure output directory exists
ensure_dir(output_dir)
log_msg(paste0("Output directory: ", output_dir))


# =============================================================================
# 1. WRITE PER-DATASET HARMONIZED CSVs
# =============================================================================
# Split merged_data by Location x Platform and write 4 separate CSVs.
# This matches the CONFIG$data$datasets convention:
#   SF_UAV, SF_SATELLITE, EF_UAV, EF_SATELLITE

dataset_dims <- list()  # Track dimensions for summary

expected_datasets <- CONFIG$data$datasets
if (is.null(expected_datasets)) {
  expected_datasets <- c("SF_UAV", "EF_UAV", "SF_SATELLITE", "EF_SATELLITE")
}

for (ds_name in expected_datasets) {
  # Combined datasets are created by 01f_create_combined.R, not by splitting
  # merged_data (which has no Platform == "COMBINED" rows).
  if (grepl("COMBINED", ds_name)) {
    log_msg(paste0("  Skipping ", ds_name, " (created in 01f_create_combined.R)"))
    next
  }

  # Parse Location and Platform from dataset name
  parts <- strsplit(ds_name, "_", fixed = TRUE)[[1]]
  if (length(parts) < 2) {
    log_msg(paste0("WARNING: Cannot parse dataset name '", ds_name,
                    "'; expected format Location_Platform"), level = "WARN")
    next
  }
  loc  <- parts[1]
  plat <- paste(parts[-1], collapse = "_")  # Handle "SATELLITE" or multi-word

  # Filter data
  if ("Location" %in% colnames(merged_data) &&
      "Platform" %in% colnames(merged_data)) {
    mask <- merged_data$Location == loc & merged_data$Platform == plat
    mask[is.na(mask)] <- FALSE
    subset_data <- merged_data[mask, , drop = FALSE]
  } else {
    log_msg(paste0("WARNING: Cannot filter for ", ds_name,
                    " (Location/Platform columns missing)"), level = "WARN")
    subset_data <- data.frame()
  }

  # Write CSV
  out_file <- file.path(output_dir, paste0(ds_name, "_harmonized.csv"))

  if (nrow(subset_data) > 0) {
    tryCatch({
      readr::write_csv(subset_data, out_file)
      log_msg(paste0("  Wrote: ", basename(out_file),
                      " (", nrow(subset_data), " rows x ",
                      ncol(subset_data), " cols)"))
      dataset_dims[[ds_name]] <- c(rows = nrow(subset_data),
                                    cols = ncol(subset_data))
    }, error = function(e) {
      log_msg(paste0("ERROR writing ", basename(out_file), ": ", e$message),
              level = "ERROR")
    })
  } else {
    log_msg(paste0("  WARNING: No data for ", ds_name, ". CSV not written."),
            level = "WARN")
    dataset_dims[[ds_name]] <- c(rows = 0L, cols = 0L)
  }
}


# =============================================================================
# 2. WRITE LAI_DAP_REFERENCE TO PROCESSED DIRECTORY
# =============================================================================

lai_dap_ref <- HARMONIZE_ENV$lai_dap_ref

if (!is.null(lai_dap_ref) && nrow(lai_dap_ref) > 0) {
  lai_out_file <- file.path(output_dir, "LAI_DAP_reference.csv")
  tryCatch({
    readr::write_csv(lai_dap_ref, lai_out_file)
    log_msg(paste0("  Wrote: LAI_DAP_reference.csv (",
                    nrow(lai_dap_ref), " rows)"))
  }, error = function(e) {
    log_msg(paste0("ERROR writing LAI_DAP_reference.csv: ", e$message),
            level = "ERROR")
  })
} else {
  log_msg("LAI DAP reference not available; skipping write", level = "WARN")
}


# =============================================================================
# 3. WRITE DATA DICTIONARY
# =============================================================================
# Creates a CSV listing every column in the harmonized data, its R type,
# and a short description based on naming conventions.

generate_column_description <- function(col_name, metadata_cols) {
  # Target variables
  if (col_name == "yield") return("Plot grain yield at 13% moisture, in bushels per acre (bu ac-1; 1 bu ac-1 = 67.25 kg ha-1)")
  if (col_name == "peak_lai") return("Peak LAI: maximum of a local regression (loess) fitted to the ten LAI readings of the plot, adjusted with the check plots")
  if (grepl("^LAI_TP\\d+$", col_name)) {
    tp_num <- sub("LAI_TP", "", col_name)
    return(paste0("Leaf Area Index at timepoint ", tp_num))
  }

  # Identifiers
  if (col_name == "Plot_ID") return("Globally unique plot identifier (Location_Ortho_ID)")
  if (col_name == "Ortho_ID") return("Orthomosaic plot ID (matches spectral extraction plot_id)")
  if (col_name == "BC3_ID") return("Genotype identifier (near-isogenic BC3F2:4 lines and checks)")
  if (col_name == "Loc_ID") return("Location-specific plot identifier")
  if (col_name == "Location") return("Field location: SF (SoyFACE) or EF (Energy Farm)")
  if (col_name == "Platform") return("Imaging platform: UAV or SATELLITE")
  if (col_name == "Line") return("Breeding category (BC3 or Primary check)")
  if (col_name == "Leaf_type") return("Leaf morphology type (Broad or Narrow)")
  if (col_name == "Spacing") return("Row spacing treatment")
  if (col_name == "ProcessedFile") return("Source extracted CSV file name")
  if (col_name == "Folder") return("Source folder name from extraction")

  # Temporal
  if (col_name == "Acquisition_Date") return("Image acquisition date (YYYY-MM-DD)")
  if (col_name == "DAP") return("Days After Planting")
  if (col_name == "Timepoint") return("Timepoint label (TP01, TP02, ...)")
  if (col_name == "Growth_Stage") return("Phenological growth stage (Vegetative/Reproductive/Maturity)")

  # QC / Metadata
  if (col_name == "Pass") return("UAV flight pass number")
  if (col_name == "Range") return("Plot range identifier within field")

  # Spectral features: {Band or VI}_{Stat} (e.g. NDVI_Mean); names with an
  # MS_ or Satellite_ part are labeled as UAV or satellite features
  stats_desc <- list(
    Mean   = "arithmetic mean across plot pixels",
    Median = "median across plot pixels",
    P10    = "10th percentile across plot pixels",
    P25    = "25th percentile across plot pixels",
    P75    = "75th percentile across plot pixels",
    P90    = "90th percentile across plot pixels",
    SD     = "standard deviation across plot pixels",
    CV     = "coefficient of variation across plot pixels",
    Min    = "minimum across plot pixels",
    Max    = "maximum across plot pixels",
    Range  = "range (max - min) across plot pixels",
    IQR    = "interquartile range across plot pixels",
    Skewness = "skewness across plot pixels",
    Kurtosis = "kurtosis (excess) across plot pixels"
  )

  for (stat_name in names(stats_desc)) {
    if (grepl(paste0("_", stat_name, "$"), col_name)) {
      prefix <- sub(paste0("_", stat_name, "$"), "", col_name)

      if (grepl("_MS_|^MS_", prefix)) {
        return(paste0("UAV spectral feature: ", prefix, " -- ", stats_desc[[stat_name]]))
      } else if (grepl("Satellite", prefix, ignore.case = TRUE)) {
        return(paste0("Satellite spectral feature: ", prefix, " -- ", stats_desc[[stat_name]]))
      } else {
        return(paste0("Spectral feature: ", prefix, " -- ", stats_desc[[stat_name]]))
      }
    }
  }

  # If no pattern matched, return a generic description
  if (col_name %in% metadata_cols) {
    return("Metadata column")
  }
  return("Feature column (auto-detected)")
}

# Build data dictionary
metadata_cols_list <- CONFIG$data$metadata_cols
dict_entries <- data.frame(
  column_name = colnames(merged_data),
  r_type      = vapply(merged_data, function(x) {
    cl <- class(x)
    paste(cl, collapse = "/")
  }, character(1)),
  description = vapply(colnames(merged_data), function(cn) {
    generate_column_description(cn, metadata_cols_list)
  }, character(1)),
  stringsAsFactors = FALSE
)

dict_out_file <- file.path(output_dir, "data_dictionary.csv")
tryCatch({
  readr::write_csv(dict_entries, dict_out_file)
  log_msg(paste0("  Wrote: data_dictionary.csv (",
                  nrow(dict_entries), " columns documented)"))
}, error = function(e) {
  log_msg(paste0("ERROR writing data_dictionary.csv: ", e$message),
          level = "ERROR")
})


# =============================================================================
# 4. WRITE CLEANING LOG
# =============================================================================
# Summarizes all transformations applied during harmonization.

cleaning_log_file <- file.path(output_dir, "cleaning_log.txt")

log_lines <- c(
  "===============================================================================",
  "Soybean Remote Sensing Pipeline -- Harmonization Cleaning Log",
  paste0("Generated: ", format(Sys.time(), "%Y-%m-%d %H:%M:%S")),
  "===============================================================================",
  ""
)

# Add the running cleaning log entries
if (exists("CLEANING_LOG") && length(CLEANING_LOG) > 0) {
  log_lines <- c(log_lines, "--- Transformation Log ---", CLEANING_LOG, "")
} else {
  log_lines <- c(log_lines, "--- Transformation Log ---", "(No entries recorded)", "")
}

# Add column removal details
removal_log <- HARMONIZE_ENV$removal_log
if (!is.null(removal_log) && nrow(removal_log) > 0) {
  log_lines <- c(log_lines, "--- Columns Removed ---")
  reason_groups <- split(removal_log$column, removal_log$reason)
  for (reason in names(reason_groups)) {
    cols <- reason_groups[[reason]]
    log_lines <- c(log_lines,
                    paste0("  ", reason, " (", length(cols), " columns):"),
                    paste0("    ", paste(head(cols, 20), collapse = ", "),
                           if (length(cols) > 20)
                             paste0(" ... and ", length(cols) - 20, " more")
                           else ""))
  }
  log_lines <- c(log_lines, "")
}

# Add final dataset dimensions
log_lines <- c(log_lines, "--- Final Dataset Dimensions ---")
for (ds_name in names(dataset_dims)) {
  dims <- dataset_dims[[ds_name]]
  log_lines <- c(log_lines,
                  paste0("  ", ds_name, ": ", dims["rows"], " rows x ",
                         dims["cols"], " cols"))
}

tryCatch({
  writeLines(log_lines, cleaning_log_file)
  log_msg(paste0("  Wrote: cleaning_log.txt"))
}, error = function(e) {
  log_msg(paste0("ERROR writing cleaning_log.txt: ", e$message),
          level = "ERROR")
})


# =============================================================================
# 5. FINAL DIMENSION SUMMARY
# =============================================================================

log_msg("Final harmonized dataset dimensions:")
for (ds_name in names(dataset_dims)) {
  dims <- dataset_dims[[ds_name]]
  log_msg(paste0("  ", ds_name, ": ", dims["rows"], " rows x ",
                  dims["cols"], " cols"))
}

total_rows <- sum(vapply(dataset_dims, function(d) d["rows"], numeric(1)))
log_msg(paste0("Total observations across all datasets: ", total_rows))

# Store dimensions in environment for master script summary
HARMONIZE_ENV$dataset_dims <- dataset_dims

step_elapsed <- as.numeric(difftime(Sys.time(), step_start, units = "secs"))
log_msg(paste0("=== 01e complete: ", format_duration(step_elapsed), " ==="))

###############################################################################
# END OF 01e_output_harmonized.R
###############################################################################
