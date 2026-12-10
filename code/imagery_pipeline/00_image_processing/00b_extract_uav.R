###############################################################################
#                                                                             #
#   Soybean Remote Sensing Pipeline -- UAV Pixel Extraction                   #
#                                                                             #
#   Extracts per-plot spectral statistics from DJI Mavic 3 Multispectral      #
#   orthomosaic GeoTIFFs using plot boundary shapefiles.  Architecture        #
#   mirrors the satellite extraction script but with UAV-specific             #
#   adaptations:                                                              #
#                                                                             #
#     - 4 bands: Green, Red, Red_edge, NIR (no Blue on this sensor)           #
#     - 12 vegetation indices (no Blue-dependent VIs like GLI, EVI, etc.)     #
#     - No date-based band configuration (UAV bands are consistent)           #
#     - Band names extracted from raster layer names at runtime               #
#                                                                             #
#   The safeguards of the satellite script apply here:                        #
#     Unified outlier mask across all bands                                   #
#     Do NOT remove negative values from vegetation indices                   #
#     Validate band assignment with NDVI sanity check                         #
#     Single-pass outlier removal at index level                              #
#     CRS check between raster and shapefile                                  #
#     Optional negative buffer for edge pixels                                #
#     MSAVI NaN guard for negative discriminant                               #
#                                                                             #
#   Core functions (verify_crs, apply_edge_buffer, extract_pixels_unified,    #
#   remove_outliers_unified_mask, compute_vegetation_indices,                 #
#   remove_vi_outliers, compute_plot_statistics, generate_qc_report) are      #
#   sourced from the satellite script to avoid code duplication.  Only        #
#   UAV-specific orchestration logic is defined here.                         #
#                                                                             #
#   Dependencies:                                                             #
#     - config/config.R          (PROJECT_ROOT, CONFIG)                       #
#     - 00_config_extraction.R   (EXTRACTION_CONFIG)                          #
#     - 00a_extract_satellite.R  (core functions)                             #
#     - R/utils_common.R         (log_msg, ensure_dir, safe_tryCatch)         #
#     - Packages: terra, sf, e1071, data.table                                #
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

# Source extraction config
source(file.path(PROJECT_ROOT, "00_image_processing", "00_config_extraction.R"))

# Source utilities
source(file.path(PROJECT_ROOT, "R", "utils_common.R"))

# Source satellite extraction script for shared core functions:
#   verify_crs, apply_edge_buffer, extract_pixels_unified,
#   remove_outliers_unified_mask, compute_vegetation_indices,
#   remove_vi_outliers, compute_plot_statistics, generate_qc_report,
#   validate_band_assignment
# Set guard flag so that sourcing the satellite script loads the functions
# without executing its main satellite processing loop.
# Save the incoming value so we can restore it -- the caller may have set
# it to TRUE to source THIS script for functions only.
.saved_source_flag <- exists(".SOURCED_FOR_FUNCTIONS_ONLY") &&
  isTRUE(.SOURCED_FOR_FUNCTIONS_ONLY)
.SOURCED_FOR_FUNCTIONS_ONLY <- TRUE
source(file.path(PROJECT_ROOT, "00_image_processing", "00a_extract_satellite.R"))
.SOURCED_FOR_FUNCTIONS_ONLY <- .saved_source_flag

# Load required packages (may already be loaded by satellite script)
suppressPackageStartupMessages({
  library(terra)
  library(sf)
  library(e1071)
  library(data.table)
})

# Initialize log file for UAV extraction
UAV_LOG_FILE <- file.path(
  EXTRACTION_CONFIG$log_dir,
  paste0("uav_extraction_", format(Sys.time(), "%Y%m%d_%H%M%S"), ".log")
)
ensure_dir(dirname(UAV_LOG_FILE))
log_msg("=== UAV Pixel Extraction Started ===", log_file = UAV_LOG_FILE)


# =============================================================================
# 1. UAV BAND NAME RESOLUTION
# =============================================================================
#' Resolve UAV band names from raster metadata
#'
#' The DJI Mavic 3 Multispectral writes band names into the raster layer metadata.
#' This function reads those names from terra::names() and maps them to the
#' standardized band nomenclature used throughout the pipeline.
#'
#' If metadata is missing or unrecognizable, falls back to the
#' EXTRACTION_CONFIG$uav_band_fallback ordering.
#'
#' @param raster_obj SpatRaster. The loaded UAV raster.
#' @param log_file Character or NULL. Path to log file.
#' @return A character vector of standardized band names, one per raster layer.

resolve_uav_band_names <- function(raster_obj, log_file = NULL) {

  n_bands    <- terra::nlyr(raster_obj)
  raw_names  <- terra::names(raster_obj)

  log_msg(paste0("UAV raster: ", n_bands, " bands. Raw layer names: [",
                 paste(raw_names, collapse = ", "), "]"),
          log_file = log_file)

  # Non-spectral bands to skip (e.g., Alpha transparency mask in DJI rasters)
  non_spectral <- c("alpha", "transparency", "mask")

  # Known DJI Mavic 3 Multispectral band name patterns
  # Sensor: 4 multispectral cameras at Green (560nm), Red (650nm),
  #         Red Edge (730nm), NIR (860nm). No Blue band.
  # Blue is kept in the map for other sensors; the fallback list has only
  # the 4 bands.
  name_map <- list(
    "Blue"     = c("blue", "Blue", "BLUE"),
    "Green"    = c("green", "Green", "GREEN", "band1", "Band1", "B1"),
    "Red"      = c("red", "Red", "RED", "band2", "Band2", "B2"),
    "Red_edge" = c("rededge", "RedEdge", "Red_edge", "red_edge",
                    "Red_edge", "Red_Edge", "RE",
                    "band3", "Band3", "B3", "rededge_.*"),
    "NIR"      = c("nir", "NIR", "near_infrared", "NearInfrared",
                    "band4", "Band4", "B4")
  )

  resolved <- character(n_bands)

  for (i in seq_len(n_bands)) {
    rname    <- raw_names[i]

    # Skip non-spectral bands (e.g., Alpha transparency mask)
    if (tolower(trimws(rname)) %in% non_spectral) {
      resolved[i] <- "_SKIP_"
      log_msg(paste0("  Band ", i, " ('", rname,
                     "'): non-spectral band, will be dropped"),
              log_file = log_file)
      next
    }

    # Normalize: replace spaces with underscores before matching.
    # This prevents "Red edge" from matching \bRed\b before reaching
    # the Red_edge patterns. Same as gsub(" ", "_", band_name).
    rname_norm <- gsub(" ", "_", rname)

    matched  <- FALSE

    for (std_name in names(name_map)) {
      patterns <- name_map[[std_name]]
      for (pat in patterns) {
        pat_norm <- gsub(" ", "_", pat)
        if (grepl(paste0("(?i)\\b", pat_norm, "\\b"), rname_norm, perl = TRUE) ||
            grepl(paste0("(?i)^", pat_norm, "$"), rname_norm, perl = TRUE) ||
            tolower(rname_norm) == tolower(pat_norm)) {
          resolved[i] <- std_name
          matched <- TRUE
          break
        }
      }
      if (matched) break
    }

    if (!matched) {
      # Try to match by position if name is generic
      resolved[i] <- paste0("Band_", i)
      log_msg(paste0("  Band ", i, " ('", rname,
                     "'): no pattern match, assigned 'Band_", i, "'"),
              level = "WARN", log_file = log_file)
    }
  }

  # Check for duplicates (same spectral band name resolved twice)
  spectral_resolved <- resolved[resolved != "_SKIP_"]
  if (any(duplicated(spectral_resolved[spectral_resolved != "" &
                                        !grepl("^Band_", spectral_resolved)]))) {
    log_msg("WARNING: Duplicate band names resolved. Check raster metadata.",
            level = "WARN", log_file = log_file)
  }

  # Fallback: if no standard names resolved, use config fallback
  n_standard <- sum(!grepl("^(Band_|_SKIP_)", resolved))
  n_spectral <- sum(resolved != "_SKIP_")
  if (n_standard == 0 && n_spectral <= length(EXTRACTION_CONFIG$uav_band_fallback)) {
    log_msg(paste0("No band names resolved from metadata. ",
                   "Using fallback: [",
                   paste(EXTRACTION_CONFIG$uav_band_fallback[1:n_spectral],
                         collapse = ", "), "]"),
            level = "WARN", log_file = log_file)
    spectral_idx <- which(resolved != "_SKIP_")
    resolved[spectral_idx] <- EXTRACTION_CONFIG$uav_band_fallback[seq_along(spectral_idx)]
  }

  log_msg(paste0("Resolved UAV band names: [",
                 paste(resolved, collapse = ", "), "]"),
          log_file = log_file)

  return(resolved)
}


# =============================================================================
# 2. UAV QC REPORT (ADAPTED FROM SATELLITE)
# =============================================================================
#' Generate UAV-specific QC report
#'
#' Same flags as generate_qc_report() of the satellite script; only the
#' output file names differ.
#'
#' @param outlier_stats data.frame. Per-plot outlier removal stats.
#' @param plot_stats data.frame. Per-plot summary statistics.
#' @param output_dir Character. Directory to write QC CSVs.
#' @param date_label Character. Label for this date.
#' @param log_file Character or NULL. Path to log file.
#' @return A data.frame of QC flags.

generate_uav_qc_report <- function(outlier_stats, plot_stats, output_dir,
                                    date_label = "", log_file = NULL) {

  log_msg("Generating UAV QC report.", log_file = log_file)
  ensure_dir(output_dir)

  qc_thresholds <- EXTRACTION_CONFIG$qc

  # Build QC flags
  qc_df <- data.frame(
    plot_id = outlier_stats$plot_id,
    n_original = outlier_stats$n_original,
    n_kept = outlier_stats$n_kept,
    pct_removed = outlier_stats$pct_removed,
    stringsAsFactors = FALSE
  )

  qc_df$flag_high_removal <- !is.na(qc_df$pct_removed) &
    qc_df$pct_removed > qc_thresholds$max_removal_pct

  qc_df$flag_low_pixels <- !is.na(qc_df$n_kept) &
    qc_df$n_kept < qc_thresholds$min_valid_pixels

  ndvi_mean_col <- "NDVI_Mean"
  if (ndvi_mean_col %in% colnames(plot_stats)) {
    ndvi_vals <- plot_stats[[ndvi_mean_col]]
    merged_ndvi <- ndvi_vals[match(qc_df$plot_id, plot_stats$plot_id)]
    qc_df$ndvi_mean <- merged_ndvi
    qc_df$flag_ndvi_suspect <- !is.na(merged_ndvi) & (
      merged_ndvi < qc_thresholds$ndvi_range[1] |
      merged_ndvi > qc_thresholds$ndvi_range[2]
    )
  } else {
    qc_df$ndvi_mean <- NA_real_
    qc_df$flag_ndvi_suspect <- FALSE
  }

  qc_df$flag_any <- qc_df$flag_high_removal | qc_df$flag_low_pixels |
    qc_df$flag_ndvi_suspect

  n_flagged <- sum(qc_df$flag_any)
  log_msg(paste0("UAV QC: ", n_flagged, "/", nrow(qc_df), " plots flagged."),
          log_file = log_file)

  qc_file <- file.path(output_dir, paste0("qc_uav_", date_label, ".csv"))
  utils::write.csv(qc_df, qc_file, row.names = FALSE)
  log_msg(paste0("UAV QC report written to: ", qc_file), log_file = log_file)

  stats_file <- file.path(output_dir,
                           paste0("outlier_stats_uav_", date_label, ".csv"))
  utils::write.csv(outlier_stats, stats_file, row.names = FALSE)

  return(qc_df)
}


# =============================================================================
# 3. SINGLE-FOLDER UAV ORCHESTRATOR
# =============================================================================
#' Process one UAV date-folder for one field
#'
#' Orchestrates the full extraction pipeline for a single field/date UAV
#' acquisition.  Uses the same core functions as satellite extraction but
#' with UAV-specific band resolution and VI list.
#'
#' @param field Character. Field code ("SF" or "EF").
#' @param date_folder Character. Name of the date folder.
#' @param config List. The EXTRACTION_CONFIG list.
#' @param log_file Character or NULL. Path to log file.
#' @return data.frame of plot-level statistics, or NULL on failure.

process_uav_folder <- function(field, date_folder, config, log_file = NULL) {

  folder_path <- file.path(config$ortho_base_path, field, "UAV", date_folder)
  log_msg(paste0("=== Processing: ", field, "/UAV/", date_folder, " ==="),
          log_file = log_file)

  # ---- Find files -------------------------------------------------------
  tif_files <- list.files(folder_path, pattern = "\\.tif$", full.names = TRUE,
                          ignore.case = TRUE)
  # Shapefiles may be in the date folder or in a Grid_files/ subdirectory
  shp_files <- list.files(folder_path, pattern = "\\.shp$", full.names = TRUE,
                          ignore.case = TRUE)
  if (length(shp_files) == 0) {
    grid_dir <- file.path(folder_path, "Grid_files")
    if (dir.exists(grid_dir)) {
      shp_files <- list.files(grid_dir, pattern = "\\.shp$", full.names = TRUE,
                              ignore.case = TRUE)
    }
  }

  if (length(tif_files) == 0) {
    log_msg(paste0("No .tif file found in: ", folder_path),
            level = "ERROR", log_file = log_file)
    return(NULL)
  }
  if (length(shp_files) == 0) {
    log_msg(paste0("No .shp file found in: ", folder_path,
                    " or its Grid_files/ subdirectory"),
            level = "ERROR", log_file = log_file)
    return(NULL)
  }

  # Prefer the multispectral data TIF over the RGB TIF.
  # UAV folders typically contain Orthomosaic.data.tif (4-band multispectral)
  # and Orthomosaic.rgb.tif (3-band visible).  We need the data TIF.
  data_tifs <- tif_files[grepl("data\\.tif$", tif_files, ignore.case = TRUE)]
  if (length(data_tifs) > 0) {
    tif_file <- data_tifs[1]
  } else {
    tif_file <- tif_files[1]
  }
  shp_file <- shp_files[1]
  if (length(tif_files) > 1) {
    log_msg(paste0("Multiple .tif files found. Selected: ", basename(tif_file)),
            level = "INFO", log_file = log_file)
  }

  # ---- Load data -------------------------------------------------------------
  log_msg(paste0("Loading UAV raster: ", basename(tif_file)),
          log_file = log_file)
  raster_obj <- terra::rast(tif_file)

  log_msg(paste0("Loading shapefile: ", basename(shp_file)),
          log_file = log_file)
  polygons <- sf::st_read(shp_file, quiet = TRUE)

  log_msg(paste0("UAV Raster: ", terra::nlyr(raster_obj), " bands, ",
                 terra::ncol(raster_obj), "x", terra::nrow(raster_obj),
                 " pixels, res=", paste(round(terra::res(raster_obj), 6),
                                        collapse = "x")),
          log_file = log_file)
  log_msg(paste0("Shapefile: ", nrow(polygons), " polygons."),
          log_file = log_file)

  # ---- Step 1: CRS check -----------------------------------
  polygons <- verify_crs(raster_obj, polygons, log_file)

  # ---- Step 2: Edge buffer ----------------------------------------
  polygons <- apply_edge_buffer(polygons, config$edge_buffer_m, log_file)

  if (nrow(polygons) == 0) {
    log_msg("No polygons remaining after buffering. Skipping.",
            level = "ERROR", log_file = log_file)
    return(NULL)
  }

  # ---- Step 3: Resolve band names from metadata (UAV-specific) ---------------
  # Unlike satellite, UAV band names come from the raster itself, not from
  # date-based configuration.
  band_names <- resolve_uav_band_names(raster_obj, log_file)

  # ---- Drop non-spectral bands (e.g., Alpha transparency mask) ---------------
  skip_idx <- which(band_names == "_SKIP_")
  if (length(skip_idx) > 0) {
    log_msg(paste0("Dropping ", length(skip_idx), " non-spectral band(s) ",
                   "at indices: [", paste(skip_idx, collapse = ", "), "]"),
            log_file = log_file)
    spectral_idx <- setdiff(seq_along(band_names), skip_idx)
    raster_obj <- terra::subset(raster_obj, spectral_idx)
    band_names <- band_names[spectral_idx]
    log_msg(paste0("Raster after dropping: ", terra::nlyr(raster_obj),
                   " bands -> [", paste(band_names, collapse = ", "), "]"),
            log_file = log_file)
  }

  # ---- CHECKPOINT: Check all required UAV bands were resolved ---------------
  expected_uav_bands <- EXTRACTION_CONFIG$uav_band_fallback  # c("Green", "Red", "Red_edge", "NIR")
  unresolved <- band_names[grepl("^Band_", band_names)]
  if (length(unresolved) > 0) {
    stop("UNRESOLVED BANDS: ", length(unresolved), " band(s) could not be ",
         "identified from raster metadata: [",
         paste(unresolved, collapse = ", "), "]. ",
         "Raw raster layer names: [",
         paste(terra::names(raster_obj), collapse = ", "), "]. ",
         "Update the name_map in resolve_uav_band_names() to handle ",
         "these layer names. This is a hard stop to prevent incorrect ",
         "band assignments from corrupting downstream analysis.")
  }
  missing_bands <- setdiff(expected_uav_bands, band_names)
  if (length(missing_bands) > 0) {
    stop("MISSING REQUIRED BANDS: The following UAV bands were not found: [",
         paste(missing_bands, collapse = ", "), "]. ",
         "Resolved bands: [", paste(band_names, collapse = ", "), "]. ",
         "Raw raster layer names: [",
         paste(terra::names(raster_obj), collapse = ", "), "]. ",
         "Check that the raster file is a multispectral orthomosaic, ",
         "not an RGB composite.")
  }
  log_msg(paste0("CHECKPOINT PASSED: All ", length(expected_uav_bands),
                 " required UAV bands resolved: [",
                 paste(band_names[band_names %in% expected_uav_bands],
                       collapse = ", "), "]"),
          log_file = log_file)

  # ---- Step 4: Extract pixels ------------------------------------------------
  pixel_df <- extract_pixels_unified(raster_obj, polygons, band_names, log_file)

  if (nrow(pixel_df) == 0) {
    log_msg("No pixels extracted. Skipping.", level = "ERROR", log_file = log_file)
    return(NULL)
  }

  # ---- Step 5: Unified outlier removal -----------------------------
  band_cols <- intersect(band_names, colnames(pixel_df))
  outlier_result <- remove_outliers_unified_mask(
    pixel_df   = pixel_df,
    band_cols  = band_cols,
    threshold  = config$outlier$threshold,
    min_pixels = config$outlier$min_pixels,
    log_file   = log_file
  )
  pixel_df      <- outlier_result$pixel_df
  outlier_stats <- outlier_result$outlier_stats

  if (nrow(pixel_df) == 0) {
    log_msg("All pixels removed by outlier filter. Skipping.",
            level = "ERROR", log_file = log_file)
    return(NULL)
  }

  # ---- Step 6: Validate band assignment ----------------------------
  # This is a HARD STOP — will error if NDVI is negative or NIR < Red
  validate_band_assignment(pixel_df, band_names, log_file = log_file)

  # ---- CHECKPOINT: Check reflectance ordering for UAV ----------------------
  if (all(c("NIR", "Red_edge") %in% colnames(pixel_df))) {
    nir_med <- median(pixel_df[["NIR"]], na.rm = TRUE)
    re_med  <- median(pixel_df[["Red_edge"]], na.rm = TRUE)
    if (!is.na(nir_med) && !is.na(re_med) && re_med > nir_med) {
      stop("REFLECTANCE ORDER ERROR: Median Red_edge (", round(re_med, 1),
           ") > Median NIR (", round(nir_med, 1), "). ",
           "For vegetation, NIR must be higher than Red_edge. ",
           "Band names are likely mis-assigned. Raw raster names: [",
           paste(terra::names(raster_obj), collapse = ", "), "]")
    }
    log_msg(paste0("Reflectance order OK: NIR (", round(nir_med, 1),
                   ") > Red_edge (", round(re_med, 1), ")"),
            log_file = log_file)
  }

  # ---- Step 7: Compute vegetation indices ----------------------
  # UAV uses the 12-VI list (no Blue-dependent indices like GLI, EVI, ARVI, etc.)
  pixel_df <- compute_vegetation_indices(pixel_df, band_names,
                                         config$uav_vi_list, log_file)

  # ---- Step 8: Single-pass VI outlier removal ----------------------
  vi_cols_present <- intersect(config$uav_vi_list, colnames(pixel_df))
  if (length(vi_cols_present) > 0) {
    pixel_df <- remove_vi_outliers(
      pixel_df   = pixel_df,
      vi_cols    = vi_cols_present,
      threshold  = config$outlier$threshold,
      min_pixels = config$outlier$min_pixels
    )
  }

  # ---- Step 9: Compute plot statistics ---------------------------------------
  feature_cols <- c(band_cols, vi_cols_present)
  plot_stats <- compute_plot_statistics(pixel_df, feature_cols,
                                        outlier_stats, log_file)

  # Add metadata columns
  plot_stats$Field    <- field
  plot_stats$Platform <- "UAV"
  plot_stats$Date     <- date_folder
  plot_stats$Source_TIF <- basename(tif_file)

  # ---- Step 10: QC report -----------------------------------------
  qc_dir     <- file.path(config$qc_output_dir, field, "UAV")
  date_label <- paste0(field, "_", gsub("[^a-zA-Z0-9]", "_", date_folder))
  generate_uav_qc_report(outlier_stats, plot_stats, qc_dir, date_label, log_file)

  log_msg(paste0("Completed: ", field, "/UAV/", date_folder,
                 " -> ", nrow(plot_stats), " plots, ",
                 ncol(plot_stats), " columns."),
          log_file = log_file)

  return(plot_stats)
}


# =============================================================================
# 4. MASTER UAV PROCESSOR
# =============================================================================
#' Process all UAV folders for all fields
#'
#' Finds all date-folders under data/orthomosaics/{field}/UAV/,
#' processes each sequentially, and saves per-date CSVs to
#' data/extracted/UAV/.  Also creates a combined master CSV.
#'
#' @param config List. The EXTRACTION_CONFIG list.
#' @return Invisible NULL.  Results are written to disk.

process_all_uav <- function(config) {

  start_time <- Sys.time()
  log_msg("========================================", log_file = UAV_LOG_FILE)
  log_msg("  UAV EXTRACTION - MASTER RUN", log_file = UAV_LOG_FILE)
  log_msg("========================================", log_file = UAV_LOG_FILE)

  # Create output directories
  uav_output_dir <- file.path(config$output_dir, "UAV")
  ensure_dir(uav_output_dir)

  # Pre-count total date folders for progress bar
  total_folders <- 0L
  for (f in config$fields) {
    up <- file.path(config$ortho_base_path, f, "UAV")
    if (dir.exists(up)) {
      total_folders <- total_folders +
        length(list.dirs(up, recursive = FALSE, full.names = FALSE))
    }
  }
  log_msg(paste0("Total UAV date folders to process: ", total_folders),
          log_file = UAV_LOG_FILE)

  pb <- txtProgressBar(min = 0, max = max(total_folders, 1L), style = 3)
  folder_counter <- 0L

  all_results <- list()
  result_idx  <- 0L

  for (field in config$fields) {
    uav_path <- file.path(config$ortho_base_path, field, "UAV")

    if (!dir.exists(uav_path)) {
      log_msg(paste0("UAV directory not found: ", uav_path,
                     ". Skipping field ", field, "."),
              level = "WARN", log_file = UAV_LOG_FILE)
      next
    }

    # Find date folders
    date_folders <- list.dirs(uav_path, recursive = FALSE, full.names = FALSE)
    if (length(date_folders) == 0) {
      log_msg(paste0("No date folders in: ", uav_path),
              level = "WARN", log_file = UAV_LOG_FILE)
      next
    }

    log_msg(paste0("Field ", field, ": found ", length(date_folders),
                   " UAV date folder(s): ",
                   paste(date_folders, collapse = ", ")),
            log_file = UAV_LOG_FILE)

    for (date_folder in date_folders) {
      result <- safe_tryCatch(
        process_uav_folder(field, date_folder, config, UAV_LOG_FILE),
        context = paste0(field, "/UAV/", date_folder),
        log_file = UAV_LOG_FILE
      )

      if (!is.null(result) && nrow(result) > 0) {
        result_idx <- result_idx + 1L
        all_results[[result_idx]] <- result

        # Save per-date CSV
        date_file <- file.path(
          uav_output_dir,
          paste0("uav_", field, "_",
                 gsub("[^a-zA-Z0-9]", "_", date_folder), ".csv")
        )
        utils::write.csv(result, date_file, row.names = FALSE)
        log_msg(paste0("Saved: ", date_file), log_file = UAV_LOG_FILE)
      }

      folder_counter <- folder_counter + 1L
      setTxtProgressBar(pb, folder_counter)
    }
  }

  close(pb)

  # Combine all results into a master CSV
  if (length(all_results) > 0) {
    all_cols <- unique(unlist(lapply(all_results, colnames)))
    for (i in seq_along(all_results)) {
      missing_cols <- setdiff(all_cols, colnames(all_results[[i]]))
      for (mc in missing_cols) {
        all_results[[i]][[mc]] <- NA
      }
      all_results[[i]] <- all_results[[i]][, all_cols, drop = FALSE]
    }

    master_df <- do.call(rbind, all_results)
    master_file <- file.path(uav_output_dir, "uav_all_combined.csv")
    utils::write.csv(master_df, master_file, row.names = FALSE)
    log_msg(paste0("Master UAV CSV: ", master_file, " (",
                   nrow(master_df), " rows x ", ncol(master_df), " cols)"),
            log_file = UAV_LOG_FILE)
  } else {
    log_msg("WARNING: No UAV extraction results produced.",
            level = "WARN", log_file = UAV_LOG_FILE)
  }

  elapsed <- as.numeric(difftime(Sys.time(), start_time, units = "secs"))
  log_msg(paste0("UAV extraction complete in ",
                 format_duration(elapsed), "."),
          log_file = UAV_LOG_FILE)

  invisible(NULL)
}


# =============================================================================
# MAIN EXECUTION
# =============================================================================
# Guard: only run when this script is executed directly, not when sourced
# by another script for function reuse.  Set .SOURCED_FOR_FUNCTIONS_ONLY
# to TRUE before source()'ing this file to load functions only.

if (!exists(".SOURCED_FOR_FUNCTIONS_ONLY") || !isTRUE(.SOURCED_FOR_FUNCTIONS_ONLY)) {
  log_msg("Starting UAV pixel extraction...", log_file = UAV_LOG_FILE)
  process_all_uav(EXTRACTION_CONFIG)
  log_msg("=== UAV Pixel Extraction Finished ===", log_file = UAV_LOG_FILE)
}
