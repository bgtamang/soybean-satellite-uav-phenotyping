###############################################################################
#                                                                             #
#   01a_load_and_validate.R                                                   #
#   Soybean Remote Sensing Pipeline -- Data Harmonization Stage               #
#                                                                             #
#   Purpose:                                                                  #
#     Load extracted CSVs and metadata files, validate structural integrity,  #
#     merge spectral data with phenotype data, and confirm target-variable    #
#     consistency across observations within each plot.                       #
#                                                                             #
#   Inputs:                                                                   #
#     - data/extracted/{Satellite,UAV}/*.csv (one per field and date)         #
#     - data/metadata/LAI_DAP_reference.csv                                   #
#     - data/metadata/Soybean_LAI_Yield.csv                                   #
#     - data/metadata/Folder_IDs.xlsx                                         #
#                                                                             #
#   Outputs (in-memory):                                                      #
#     - HARMONIZE_ENV$spectral_data   (combined extracted data)               #
#     - HARMONIZE_ENV$phenotype_data  (yield, LAI, plot metadata)             #
#     - HARMONIZE_ENV$folder_ids      (folder-to-timepoint mapping)           #
#     - HARMONIZE_ENV$lai_dap_ref     (LAI measurement DAP reference)         #
#     - HARMONIZE_ENV$merged_data     (spectral + phenotype merged)           #
#                                                                             #
#   Dependencies:                                                             #
#     - config/config.R (CONFIG)                                              #
#     - R/utils_common.R (log_msg, ensure_dir)                                #
#     - R/utils_data.R (validate_data_structure,                              #
#                        validate_target_constant_per_plot)                   #
#     - dplyr, readr, readxl                                                  #
#                                                                             #
#   Author:  Bishal G. Tamang                                                 #
#                                                                             #
###############################################################################

log_msg("=== 01a: Load and Validate ===")
step_start <- Sys.time()

# ---- Ensure required packages are available --------------------------------
if (!requireNamespace("dplyr", quietly = TRUE))
  stop("01a: Package 'dplyr' is required but not installed.", call. = FALSE)
if (!requireNamespace("readr", quietly = TRUE))
  stop("01a: Package 'readr' is required but not installed.", call. = FALSE)
if (!requireNamespace("readxl", quietly = TRUE))
  stop("01a: Package 'readxl' is required but not installed.", call. = FALSE)

suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
  library(readxl)
})

# ---- Initialize harmonization environment ----------------------------------
# HARMONIZE_ENV is a shared list passed between harmonization steps.
# It is created here and populated incrementally by each sub-script.
if (!exists("HARMONIZE_ENV")) {
  HARMONIZE_ENV <- list()
}

# Also initialize a cleaning log to record all transformations
if (!exists("CLEANING_LOG")) {
  CLEANING_LOG <- character(0)
}

cleaning_log_entry <- function(entry) {
  CLEANING_LOG <<- c(CLEANING_LOG, paste0("[", format(Sys.time(), "%H:%M:%S"), "] ", entry))
  log_msg(entry)
}

# =============================================================================
# 1. LOAD EXTRACTED SPECTRAL DATA
# =============================================================================
# CSV files written by the extraction step, one per field and date:
# data/extracted/{Satellite,UAV}/{platform}_{Field}_{date folder}.csv,
# e.g. satellite_SF_SF_7_1_24.csv.

extracted_dir <- CONFIG$paths$data_extracted
if (!dir.exists(extracted_dir)) {
  stop("01a: Extracted data directory not found: ", extracted_dir, call. = FALSE)
}

csv_files <- list.files(extracted_dir, pattern = "\\.csv$",
                        full.names = TRUE, recursive = TRUE)

if (length(csv_files) == 0) {
  stop("01a: No CSV files found in: ", extracted_dir, call. = FALSE)
}

log_msg(paste0("Found ", length(csv_files), " CSV files in: ", extracted_dir))

# Parse location and platform from file names: each name contains "SF" or
# "EF" and "uav" or "satellite" (platform matched in any case).
spectral_list <- list()

for (csv_path in csv_files) {
  fname <- basename(csv_path)

  # Skip master combined CSVs (they duplicate individual date files)
  if (grepl("all_combined", fname, ignore.case = TRUE)) {
    log_msg(paste0("  Skipping aggregate file: ", fname))
    next
  }

  # Determine Location
  location <- NA_character_
  if (grepl("SF", fname, ignore.case = FALSE)) {
    location <- "SF"
  } else if (grepl("EF", fname, ignore.case = FALSE)) {
    location <- "EF"
  }

  # Determine Platform
  platform <- NA_character_
  if (grepl("UAV", fname, ignore.case = TRUE)) {
    platform <- "UAV"
  } else if (grepl("SATELLITE", fname, ignore.case = TRUE)) {
    platform <- "SATELLITE"
  } else if (grepl("Satellite", fname, ignore.case = FALSE)) {
    platform <- "SATELLITE"
  }

  # Read the CSV
  df <- tryCatch(
    readr::read_csv(csv_path, show_col_types = FALSE),
    error = function(e) {
      log_msg(paste0("WARNING: Failed to read ", fname, ": ", e$message),
              level = "WARN")
      return(NULL)
    }
  )

  if (is.null(df) || nrow(df) == 0) {
    log_msg(paste0("Skipping empty or unreadable file: ", fname), level = "WARN")
    next
  }

  # Convert tibble to data.frame for consistency
  df <- as.data.frame(df)

  # Rename plot_id -> Ortho_ID if needed (extraction uses lowercase "plot_id"
  # which corresponds to the orthomosaic polygon ID in the shapefile)
  if ("plot_id" %in% colnames(df) && !"Ortho_ID" %in% colnames(df)) {
    colnames(df)[colnames(df) == "plot_id"] <- "Ortho_ID"
  }

  # Add Location column. Prefer the existing "Field" column from extraction
  # CSVs, which contains "SF" or "EF". Fall back to filename-based detection.
  if (!"Location" %in% colnames(df)) {
    if ("Field" %in% colnames(df)) {
      df$Location <- df$Field
    } else if (!is.na(location)) {
      df$Location <- location
    } else {
      log_msg(paste0("WARNING: Cannot determine Location from file name: ", fname),
              level = "WARN")
      df$Location <- NA_character_
    }
  }

  if (!"Platform" %in% colnames(df)) {
    if (is.na(platform)) {
      log_msg(paste0("WARNING: Cannot determine Platform from file name: ", fname),
              level = "WARN")
    }
    df$Platform <- platform
  } else {
    # Normalize Platform to uppercase to match CONFIG convention
    # (extracted CSVs may contain "Satellite" instead of "SATELLITE")
    df$Platform <- toupper(df$Platform)
  }

  # Store the source file name for traceability
  df$ProcessedFile <- fname

  spectral_list[[length(spectral_list) + 1]] <- df

  log_msg(paste0("  Loaded: ", fname, " (", nrow(df), " rows x ", ncol(df),
                  " cols) [Location=", location, ", Platform=", platform, "]"))
}

if (length(spectral_list) == 0) {
  stop("01a: No valid spectral data files were loaded.", call. = FALSE)
}

# Combine all spectral data into a single data.frame.
# Use bind_rows to handle any column mismatches across files gracefully.
spectral_data <- dplyr::bind_rows(spectral_list)

log_msg(paste0("Combined spectral data: ", nrow(spectral_data), " rows x ",
                ncol(spectral_data), " cols"))

# Drop junk columns (e.g., "...1", "...25") from spectral data
spec_junk <- grep("^\\.{3}\\d+$", colnames(spectral_data), value = TRUE)
if (length(spec_junk) > 0) {
  spectral_data <- spectral_data[, !colnames(spectral_data) %in% spec_junk,
                                    drop = FALSE]
  log_msg(paste0("Dropped ", length(spec_junk),
                  " junk columns from spectral data: ",
                  paste(spec_junk, collapse = ", ")))
}

cleaning_log_entry(paste0("Loaded ", length(csv_files), " extracted CSV files into ",
                           nrow(spectral_data), " total rows"))

# Validate that Location and Platform are populated
n_missing_loc <- sum(is.na(spectral_data$Location))
n_missing_plat <- sum(is.na(spectral_data$Platform))
if (n_missing_loc > 0) {
  log_msg(paste0("WARNING: ", n_missing_loc,
                  " rows have missing Location values"), level = "WARN")
}
if (n_missing_plat > 0) {
  log_msg(paste0("WARNING: ", n_missing_plat,
                  " rows have missing Platform values"), level = "WARN")
}


# =============================================================================
# 2. LOAD METADATA FILES
# =============================================================================

metadata_dir <- CONFIG$paths$data_metadata
if (!dir.exists(metadata_dir)) {
  stop("01a: Metadata directory not found: ", metadata_dir, call. = FALSE)
}

# ---- 2a. LAI DAP Reference -------------------------------------------------
lai_dap_path <- file.path(metadata_dir, "LAI_DAP_reference.csv")
if (!file.exists(lai_dap_path)) {
  log_msg("WARNING: LAI_DAP_reference.csv not found. LAI-DAP mapping will be skipped.",
          level = "WARN")
  lai_dap_ref <- NULL
} else {
  lai_dap_ref <- tryCatch(
    as.data.frame(readr::read_csv(lai_dap_path, show_col_types = FALSE)),
    error = function(e) {
      log_msg(paste0("ERROR reading LAI_DAP_reference.csv: ", e$message),
              level = "ERROR")
      NULL
    }
  )
  if (!is.null(lai_dap_ref)) {
    log_msg(paste0("Loaded LAI_DAP_reference: ", nrow(lai_dap_ref), " rows x ",
                    ncol(lai_dap_ref), " cols"))
  }
}

# ---- 2b. Soybean LAI & Yield -----------------------------------------------
# Contains: yield, peak_lai, LAI_TP01..LAI_TP10, Ortho_ID, BC3_ID, Line, Leaf_type, Spacing
phenotype_path <- file.path(metadata_dir, "Soybean_LAI_Yield.csv")
if (!file.exists(phenotype_path)) {
  stop("01a: Required file Soybean_LAI_Yield.csv not found in: ", metadata_dir,
       call. = FALSE)
}

phenotype_data <- tryCatch(
  as.data.frame(readr::read_csv(phenotype_path, show_col_types = FALSE)),
  error = function(e) {
    stop("01a: Failed to read Soybean_LAI_Yield.csv: ", e$message, call. = FALSE)
  }
)

log_msg(paste0("Loaded phenotype data: ", nrow(phenotype_data), " rows x ",
                ncol(phenotype_data), " cols"))

# Drop junk columns created by trailing commas in the CSV (e.g., "...25", "...26")
junk_cols <- grep("^\\.{3}\\d+$", colnames(phenotype_data), value = TRUE)
if (length(junk_cols) > 0) {
  phenotype_data <- phenotype_data[, !colnames(phenotype_data) %in% junk_cols,
                                     drop = FALSE]
  log_msg(paste0("Dropped ", length(junk_cols),
                  " junk columns from phenotype data: ",
                  paste(junk_cols, collapse = ", ")))
  cleaning_log_entry(paste0("Removed junk columns from phenotype CSV: ",
                             paste(junk_cols, collapse = ", ")))
}

# Validate required phenotype columns
# Ortho_ID links phenotype to spectral data (shapefile plot_id)
# BC3_ID is the unique genotype identifier
required_pheno_cols <- c("Ortho_ID", "BC3_ID")
optional_pheno_cols <- c("yield", "peak_lai", "Line", "Leaf_type", "Spacing",
                         "Location", "Loc_ID")

missing_required <- setdiff(required_pheno_cols, colnames(phenotype_data))
if (length(missing_required) > 0) {
  stop("01a: Phenotype data missing required columns: ",
       paste(missing_required, collapse = ", "), call. = FALSE)
}

present_optional <- intersect(optional_pheno_cols, colnames(phenotype_data))
missing_optional <- setdiff(optional_pheno_cols, colnames(phenotype_data))
if (length(missing_optional) > 0) {
  log_msg(paste0("Note: Phenotype data missing optional columns: ",
                  paste(missing_optional, collapse = ", ")), level = "WARN")
}

# ---- 2c. Folder IDs (Excel) ------------------------------------------------
# Maps folder names to timepoint labels (e.g., TP01, TP02, ...)
folder_ids_path <- file.path(metadata_dir, "Folder_IDs.xlsx")
if (!file.exists(folder_ids_path)) {
  log_msg("WARNING: Folder_IDs.xlsx not found. Timepoint mapping will be skipped.",
          level = "WARN")
  folder_ids <- NULL
} else {
  folder_ids <- tryCatch(
    as.data.frame(readxl::read_excel(folder_ids_path)),
    error = function(e) {
      log_msg(paste0("ERROR reading Folder_IDs.xlsx: ", e$message),
              level = "ERROR")
      NULL
    }
  )
  if (!is.null(folder_ids)) {
    log_msg(paste0("Loaded Folder_IDs: ", nrow(folder_ids), " rows x ",
                    ncol(folder_ids), " cols"))
  }
}


# =============================================================================
# 3. VALIDATE ORTHO_ID CROSS-REFERENCING
# =============================================================================
# Ortho_ID in spectral data (from shapefile plot_id) must match Ortho_ID
# in phenotype data.  This is the bridge between spectral and phenotype.

if ("Ortho_ID" %in% colnames(spectral_data)) {
  spectral_ortho_ids <- unique(spectral_data$Ortho_ID)
  phenotype_ortho_ids <- unique(phenotype_data$Ortho_ID)

  # Plots in spectral data but not in phenotype data
  missing_from_phenotype <- setdiff(spectral_ortho_ids, phenotype_ortho_ids)
  if (length(missing_from_phenotype) > 0) {
    log_msg(paste0("WARNING: ", length(missing_from_phenotype),
                    " Ortho_ID(s) in spectral data not found in phenotype data: ",
                    paste(head(missing_from_phenotype, 10), collapse = ", "),
                    if (length(missing_from_phenotype) > 10) " ..." else ""),
            level = "WARN")
    cleaning_log_entry(paste0("Ortho_ID mismatch: ", length(missing_from_phenotype),
                               " spectral Ortho_IDs not in phenotype data"))
  }

  # Plots in phenotype data but not in spectral data (informational)
  missing_from_spectral <- setdiff(phenotype_ortho_ids, spectral_ortho_ids)
  if (length(missing_from_spectral) > 0) {
    log_msg(paste0("Note: ", length(missing_from_spectral),
                    " Ortho_ID(s) in phenotype data not found in spectral data"),
            level = "WARN")
  }

  log_msg(paste0("Ortho_ID cross-reference: ", length(spectral_ortho_ids),
                  " spectral, ", length(phenotype_ortho_ids), " phenotype, ",
                  length(intersect(spectral_ortho_ids, phenotype_ortho_ids)),
                  " matched"))
} else {
  log_msg("WARNING: 'Ortho_ID' column not found in spectral data. Cannot cross-reference.",
          level = "WARN")
}


# =============================================================================
# 4. MERGE SPECTRAL DATA WITH PHENOTYPE DATA
# =============================================================================
# Merge by Ortho_ID + Location.  Ortho_ID is the orthomosaic polygon ID
# (from the shapefile) that links spectral extractions to phenotype records.

if ("Ortho_ID" %in% colnames(spectral_data) &&
    "Ortho_ID" %in% colnames(phenotype_data)) {

  # Ensure Ortho_ID is character in both (extraction writes numeric,
  # phenotype CSV may have character IDs)
  spectral_data$Ortho_ID  <- as.character(spectral_data$Ortho_ID)
  phenotype_data$Ortho_ID <- as.character(phenotype_data$Ortho_ID)

  # Merge on Ortho_ID + Location (Location disambiguates plots across sites)
  merge_keys <- "Ortho_ID"
  if ("Location" %in% colnames(phenotype_data) &&
      "Location" %in% colnames(spectral_data)) {
    merge_keys <- c("Ortho_ID", "Location")
  }

  # Identify columns in phenotype_data that are NOT already in spectral_data
  # (aside from merge keys) to avoid .x/.y duplication
  pheno_cols_to_add <- setdiff(colnames(phenotype_data), colnames(spectral_data))
  pheno_cols_to_add <- union(merge_keys, pheno_cols_to_add)

  merged_data <- dplyr::left_join(
    spectral_data,
    phenotype_data[, pheno_cols_to_add, drop = FALSE],
    by = merge_keys
  )

  n_before <- nrow(spectral_data)
  n_after <- nrow(merged_data)

  log_msg(paste0("Merged spectral + phenotype data by: ",
                  paste(merge_keys, collapse = ", "),
                  " (", n_before, " -> ", n_after, " rows)"))

  if (n_after > n_before) {
    log_msg(paste0("WARNING: Row count increased after merge (",
                    n_before, " -> ", n_after,
                    "). Check for duplicate Ortho_IDs in phenotype data."),
            level = "WARN")
  }

  # Create globally unique Plot_ID = Location_Ortho_ID
  # This is used throughout the pipeline for plot-level operations
  merged_data$Plot_ID <- paste(merged_data$Location,
                                merged_data$Ortho_ID, sep = "_")

  cleaning_log_entry(paste0("Merged spectral + phenotype by ",
                             paste(merge_keys, collapse = "+"),
                             ": ", n_after, " rows. ",
                             "Created Plot_ID = Location_Ortho_ID"))
} else {
  log_msg("WARNING: Cannot merge -- Ortho_ID not found in both datasets.",
          level = "WARN")
  merged_data <- spectral_data
  if ("Ortho_ID" %in% colnames(merged_data) &&
      "Location" %in% colnames(merged_data)) {
    merged_data$Plot_ID <- paste(merged_data$Location,
                                  merged_data$Ortho_ID, sep = "_")
  }
}


# =============================================================================
# 5. VALIDATE TARGET CONSTANT PER PLOT
# =============================================================================
# yield and peak_lai should have a single value per Plot_ID (they are
# plot-level measurements, not time-varying). If they vary within a plot,
# it indicates a data aggregation error.

target_vars_to_check <- intersect(c("yield", "peak_lai"), colnames(merged_data))
for (tvar in target_vars_to_check) {
  is_valid <- validate_target_constant_per_plot(merged_data, tvar)
  if (!is_valid) {
    cleaning_log_entry(paste0("WARNING: '", tvar,
                               "' is not constant within all plots"))
  } else {
    cleaning_log_entry(paste0("PASS: '", tvar,
                               "' is constant within all plots"))
  }
}


# =============================================================================
# 6. FLAG AND FILTER CHECK / CONTROL PLOTS
# =============================================================================
# In the Type II Modified Augmented Design, parental lines are replicated
# across blocks as checks.  Three parental genotypes exist:
#
#   LD11  = LD11-2170 (broad-leaf recurrent parent)  — RETAINED
#   713A  = PI 612713A (narrow-leaf donor parent 1)   — EXCLUDED
#   745   = PI 547745 (narrow-leaf donor parent 2)    — EXCLUDED
#
# Donor parents (713A, 745) are genetically distant from the NIL population
# and are excluded from modeling. The recurrent parent LD11 is retained
# because at BC3, all NILs share ~93.75% of their genome with LD11; it is
# genetically representative of the population background.
#
# Set exclude_checks = FALSE in config.R to include all plots (sensitivity).

check_ids      <- CONFIG$data$check_ids %||% c("713A", "745")
exclude_checks <- CONFIG$data$exclude_checks %||% TRUE

if ("BC3_ID" %in% colnames(merged_data) && length(check_ids) > 0) {

  # Flag check plots (BC3_ID matches donor parent IDs like "713A", "745")
  merged_data$Is_Check <- as.character(merged_data$BC3_ID) %in%
                           as.character(check_ids)

  n_check <- sum(merged_data$Is_Check)
  n_nil   <- sum(!merged_data$Is_Check)

  log_msg(paste0("Check plot identification: ", n_check, " check rows, ",
                  n_nil, " NIL rows"))

  # Report check distribution
  if (n_check > 0) {
    check_ids_found <- unique(merged_data$BC3_ID[merged_data$Is_Check])
    log_msg(paste0("  Check BC3_IDs found: ",
                    paste(check_ids_found, collapse = ", ")))

    if ("Location" %in% colnames(merged_data)) {
      for (loc in unique(merged_data$Location[!is.na(merged_data$Location)])) {
        loc_checks <- sum(merged_data$Is_Check & merged_data$Location == loc,
                          na.rm = TRUE)
        loc_nils   <- sum(!merged_data$Is_Check & merged_data$Location == loc,
                          na.rm = TRUE)
        log_msg(paste0("  ", loc, ": ", loc_checks, " check rows, ",
                        loc_nils, " NIL rows"))
      }
    }

    if ("Line" %in% colnames(merged_data)) {
      check_lines <- unique(merged_data$Line[merged_data$Is_Check])
      log_msg(paste0("  Check Line values: ",
                      paste(check_lines, collapse = ", ")))
    }
  }

  # Filter out checks if configured
  if (exclude_checks && n_check > 0) {
    # Save check data separately for potential sensitivity analysis
    HARMONIZE_ENV$check_data <- merged_data[merged_data$Is_Check, , drop = FALSE]
    merged_data <- merged_data[!merged_data$Is_Check, , drop = FALSE]

    log_msg(paste0("EXCLUDED ", n_check, " check rows from modeling data. ",
                    "Remaining: ", nrow(merged_data), " NIL rows."))
    log_msg("  (Check data saved to HARMONIZE_ENV$check_data for sensitivity analysis)")
    cleaning_log_entry(paste0("Excluded ", n_check,
                               " check/control rows (BC3_IDs: ",
                               paste(check_ids_found, collapse = ", "), ")"))
  } else if (!exclude_checks) {
    log_msg("Check plots INCLUDED in modeling data (exclude_checks = FALSE)")
    cleaning_log_entry("Check plots retained in modeling data")
  }

} else {
  merged_data$Is_Check <- FALSE
  log_msg("No BC3_ID column found or no check_ids configured; all rows treated as NILs",
          level = "WARN")
}


# =============================================================================
# 7. STORE RESULTS IN HARMONIZE_ENV
# =============================================================================

HARMONIZE_ENV$spectral_data  <- spectral_data
HARMONIZE_ENV$phenotype_data <- phenotype_data
HARMONIZE_ENV$folder_ids     <- folder_ids
HARMONIZE_ENV$lai_dap_ref    <- lai_dap_ref
HARMONIZE_ENV$merged_data    <- merged_data

# Log final dimensions
log_msg(paste0("HARMONIZE_ENV populated:"))
log_msg(paste0("  spectral_data:  ", nrow(spectral_data), " rows x ",
                ncol(spectral_data), " cols"))
log_msg(paste0("  phenotype_data: ", nrow(phenotype_data), " rows x ",
                ncol(phenotype_data), " cols"))
log_msg(paste0("  merged_data:    ", nrow(merged_data), " rows x ",
                ncol(merged_data), " cols"))

step_elapsed <- as.numeric(difftime(Sys.time(), step_start, units = "secs"))
log_msg(paste0("=== 01a complete: ", format_duration(step_elapsed), " ==="))

###############################################################################
# END OF 01a_load_and_validate.R
###############################################################################
