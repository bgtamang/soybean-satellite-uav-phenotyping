###############################################################################
#                                                                             #
#   Soybean Remote Sensing Pipeline -- Satellite Pixel Extraction             #
#                                                                             #
#   Extracts per-plot spectral statistics from Pléiades Neo (Airbus)          #
#   orthomosaic GeoTIFFs using plot boundary shapefiles.                      #
#                                                                             #
#   Processing flow per date-folder:                                          #
#     1. Load raster (.tif) and shapefile (.shp)                              #
#     2. Check CRS match; reproject shapefile if needed                       #
#     3. Optionally buffer polygons inward                                    #
#     4. Determine band configuration by date                                 #
#     5. Extract all pixels for all plots (terra::extract)                    #
#     6. Remove outliers with unified mask across bands                       #
#     7. Validate band assignment via NDVI sanity check                       #
#     8. Compute vegetation indices at pixel level                            #
#     9. Single-pass VI outlier removal                                       #
#    10. Compute 16 summary statistics per plot per feature                   #
#    11. Generate QC report                                                   #
#    12. Save results CSV                                                     #
#                                                                             #
#   Safeguards:                                                               #
#     Unified outlier mask across all bands                                   #
#     Do NOT remove negative values from vegetation indices                   #
#     Validate band assignment with NDVI sanity check                         #
#     Single-pass outlier removal at index level                              #
#     CRS check between raster and shapefile                                  #
#     Optional negative buffer for edge pixels                                #
#     MSAVI NaN guard for negative discriminant                               #
#                                                                             #
#   Dependencies:                                                             #
#     - config/config.R          (PROJECT_ROOT, CONFIG)                       #
#     - 00_config_extraction.R   (EXTRACTION_CONFIG)                          #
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

# Load required packages
suppressPackageStartupMessages({
  library(terra)
  library(sf)
  library(e1071)
  library(data.table)
})

# Initialize log file for this run
LOG_FILE <- file.path(
  EXTRACTION_CONFIG$log_dir,
  paste0("satellite_extraction_", format(Sys.time(), "%Y%m%d_%H%M%S"), ".log")
)
ensure_dir(dirname(LOG_FILE))
log_msg("=== Satellite Pixel Extraction Started ===", log_file = LOG_FILE)


# =============================================================================
# 1. CRS CHECK
# =============================================================================
#' Check and reconcile CRS between raster and polygon layers
#'
#' If the raster and polygons have different coordinate reference
#' systems, the shapefile is reprojected to match the raster CRS.  This
#' prevents silent spatial misalignment that would cause incorrect pixel
#' extraction.  The raster CRS is treated as authoritative because
#' reprojecting rasters degrades pixel values through resampling.
#'
#' @param raster_obj SpatRaster. The loaded raster object (terra).
#' @param polygons sf object. The plot boundary polygons.
#' @param log_file Character or NULL. Path to log file.
#' @return The polygons object, reprojected if necessary.

verify_crs <- function(raster_obj, polygons, log_file = NULL) {

  raster_crs <- terra::crs(raster_obj, describe = TRUE)
  raster_wkt <- terra::crs(raster_obj)
  poly_wkt   <- sf::st_crs(polygons)$wkt

  log_msg(paste0("Raster CRS: ", raster_crs$name,
                 " (EPSG:", raster_crs$code, ")"),
          log_file = log_file)
  log_msg(paste0("Shapefile CRS: ", sf::st_crs(polygons)$input),
          log_file = log_file)

  # Compare WKT strings -- if both are NA/empty, warn

  if (is.na(raster_wkt) || raster_wkt == "") {
    log_msg("WARNING: Raster has no CRS defined. Cannot verify alignment.",
            level = "WARN", log_file = log_file)
    return(polygons)
  }

  if (is.na(poly_wkt) || poly_wkt == "") {
    log_msg("WARNING: Shapefile has no CRS defined. Assuming raster CRS.",
            level = "WARN", log_file = log_file)
    sf::st_crs(polygons) <- sf::st_crs(raster_wkt)
    return(polygons)
  }

  # Compare CRS -- st_crs comparison handles EPSG equivalence
  if (sf::st_crs(polygons) != sf::st_crs(raster_wkt)) {
    log_msg("CRS MISMATCH detected. Reprojecting polygons to raster CRS.",
            level = "WARN", log_file = log_file)
    polygons <- sf::st_transform(polygons, crs = sf::st_crs(raster_wkt))
    log_msg("Polygons reprojected successfully.", log_file = log_file)
  } else {
    log_msg("CRS match confirmed.", log_file = log_file)
  }

  return(polygons)
}


# =============================================================================
# 2. EDGE BUFFER
# =============================================================================
#' Apply optional negative buffer to erode polygon edges
#'
#' Mixed pixels at plot boundaries contaminate spectral statistics.
#' A negative buffer shrinks each polygon inward, excluding edge pixels that
#' may overlap adjacent plots or bare soil.
#'
#' Polygons that become empty (area = 0) after buffering are flagged and
#' removed.  This typically happens for very narrow or small plots where the
#' buffer exceeds the polygon half-width.
#'
#' @param polygons sf object. Plot boundary polygons.
#' @param buffer_m Numeric or NULL. Buffer distance in meters.  If NULL, no
#'   buffering is applied.  Must be positive; the function applies it as a
#'   negative distance internally.
#' @param log_file Character or NULL. Path to log file.
#' @return The (possibly buffered) sf object, with empty polygons removed.

apply_edge_buffer <- function(polygons, buffer_m, log_file = NULL) {

  if (is.null(buffer_m)) {
    log_msg("Edge buffer: disabled (NULL).", log_file = log_file)
    return(polygons)
  }

  n_before <- nrow(polygons)
  log_msg(paste0("Applying negative edge buffer of ", buffer_m, " m to ",
                 n_before, " polygons."),
          log_file = log_file)

  # Apply negative buffer (shrink inward)
  polygons_buffered <- sf::st_buffer(polygons, dist = -buffer_m)

  # Check for empty geometries
  is_empty <- sf::st_is_empty(polygons_buffered)
  n_empty  <- sum(is_empty)

  if (n_empty > 0) {
    log_msg(paste0("WARNING: ", n_empty, " polygon(s) became empty after ",
                   buffer_m, " m buffer (too small). These plots are excluded."),
            level = "WARN", log_file = log_file)
    polygons_buffered <- polygons_buffered[!is_empty, ]
  }

  n_after <- nrow(polygons_buffered)
  log_msg(paste0("After buffering: ", n_after, " of ", n_before,
                 " polygons retained."),
          log_file = log_file)

  return(polygons_buffered)
}


# =============================================================================
# 3. BAND CONFIGURATION
# =============================================================================
#' Determine satellite band configuration based on acquisition date
#'
#' Pléiades Neo band ordering changed during the
#' 2024 growing season.  Early-season imagery has a different band layout
#' than late-season imagery.  This function matches the date code from the
#' folder name against known date patterns to select the correct mapping.
#'
#' @param date_code Character. The date portion of the folder name, e.g.
#'   "7-1-24", "8-15-24".
#' @param log_file Character or NULL. Path to log file.
#' @return A character vector of band names (length = number of bands),
#'   ordered by band position (1, 2, 3, ...).

determine_band_config <- function(date_code, log_file = NULL) {

  configs <- EXTRACTION_CONFIG$satellite_band_configs

  # Check early-date patterns first (simple substring match)
  # Note: "7-1-24" cannot accidentally match "7-10-24" because the
  # character after "7-1" is "-" vs "0", so fixed matching is safe.
  # Word-boundary regex (\b) fails here because folder names like
  # "SF_7-1-24" have _ before the digit, and _ is a word character.
  for (pattern in configs$early$date_patterns) {
    if (grepl(pattern, date_code, fixed = TRUE)) {
      log_msg(paste0("Band config: EARLY season (matched '", pattern,
                     "' in '", date_code, "')"),
              log_file = log_file)
      log_msg(paste0("  Bands: ",
                     paste(seq_along(configs$early$band_names), "=",
                           configs$early$band_names, collapse = ", ")),
              log_file = log_file)
      return(configs$early$band_names)
    }
  }

  # Default to late-season config
  log_msg(paste0("Band config: LATE season (default for '", date_code, "')"),
          log_file = log_file)
  log_msg(paste0("  Bands: ",
                 paste(seq_along(configs$late$band_names), "=",
                       configs$late$band_names, collapse = ", ")),
          log_file = log_file)
  return(configs$late$band_names)
}


# =============================================================================
# 4. BAND ASSIGNMENT VALIDATION
# =============================================================================
#' Validate band assignment using NDVI sanity check
#'
#' After extracting pixels with a given band assignment,
#' compute median NDVI = (NIR - Red) / (NIR + Red) per plot.  During the
#' growing season, healthy soybean canopy should produce NDVI > 0 for the
#' majority of plots.  If median NDVI < 0 for most plots, the band
#' assignment is likely wrong (NIR and Red swapped).
#'
#' The check stops with an error when fewer than half of the plots (with
#' at least 5 plots) have a positive median NDVI, or when the median Red
#' exceeds the median NIR.  A low but positive NDVI (early season,
#' senescence) passes.
#'
#' @param pixel_df data.frame. Extracted pixel values with named band columns.
#' @param band_names Character vector. Band names in positional order.
#' @param plot_id_col Character. Name of the column identifying plots.
#' @param log_file Character or NULL. Path to log file.
#' @return Invisible TRUE if the checks pass; invisible FALSE if NIR or Red
#'   is not among the band names.

validate_band_assignment <- function(pixel_df, band_names, plot_id_col = "plot_id",
                                     log_file = NULL) {

  # Check that NIR and Red exist in the band names
  if (!("NIR" %in% band_names) || !("Red" %in% band_names)) {
    log_msg("Cannot validate band assignment: NIR or Red not in band names.",
            level = "WARN", log_file = log_file)
    return(invisible(FALSE))
  }

  # Compute NDVI per pixel
  nir_vals <- pixel_df[["NIR"]]
  red_vals <- pixel_df[["Red"]]
  denom    <- nir_vals + red_vals

  # Avoid division by zero
  ndvi <- ifelse(abs(denom) < 1e-10, NA_real_, (nir_vals - red_vals) / denom)

  # Compute median NDVI per plot
  plot_ids    <- pixel_df[[plot_id_col]]
  median_ndvi <- tapply(ndvi, plot_ids, median, na.rm = TRUE)

  # Check: what fraction of plots have positive median NDVI?
  n_positive  <- sum(median_ndvi > 0, na.rm = TRUE)
  n_total     <- sum(!is.na(median_ndvi))
  frac_positive <- if (n_total > 0) n_positive / n_total else 0

  log_msg(paste0("NDVI sanity check: ", n_positive, "/", n_total,
                 " plots (", round(frac_positive * 100, 1),
                 "%) have positive median NDVI. ",
                 "Overall median NDVI = ",
                 round(median(median_ndvi, na.rm = TRUE), 3)),
          log_file = log_file)

  if (frac_positive < 0.5 && n_total >= 5) {
    stop("BAND ASSIGNMENT ERROR: Less than 50% of plots have positive ",
         "median NDVI (", round(frac_positive * 100, 1), "%). ",
         "NIR and Red bands are almost certainly swapped. ",
         "Check satellite_band_configs in 00_config_extraction.R. ",
         "Median NDVI = ", round(median(median_ndvi, na.rm = TRUE), 3),
         ". This is a hard stop to prevent corrupted data from ",
         "propagating downstream.")
  }

  # Additional checkpoint: check NIR > Red in median reflectance
  # (physically required for vegetation canopies)
  if ("NIR" %in% colnames(pixel_df) && "Red" %in% colnames(pixel_df)) {
    nir_med <- median(pixel_df[["NIR"]], na.rm = TRUE)
    red_med <- median(pixel_df[["Red"]], na.rm = TRUE)
    if (!is.na(nir_med) && !is.na(red_med) && red_med > nir_med) {
      stop("REFLECTANCE ORDER ERROR: Median Red (", round(red_med, 1),
           ") > Median NIR (", round(nir_med, 1), "). ",
           "For vegetation, NIR must always be higher than Red. ",
           "Band assignment is wrong. Check satellite_band_configs ",
           "in 00_config_extraction.R.")
    }
    log_msg(paste0("Reflectance order OK: NIR (", round(nir_med, 1),
                   ") > Red (", round(red_med, 1), ")"),
            log_file = log_file)
  }

  return(invisible(TRUE))
}


# =============================================================================
# 5. PIXEL EXTRACTION
# =============================================================================
#' Extract all pixel values for all plots from a raster
#'
#' Uses terra::extract() to pull pixel values from every band for every
#' polygon in a single call.  Returns a tidy data.frame with one row per
#' pixel per plot, suitable for downstream outlier removal and VI computation.
#'
#' @param raster_obj SpatRaster. The loaded multi-band raster.
#' @param polygons sf object or SpatVector. Plot boundary polygons.
#' @param band_names Character vector. Names to assign to the band columns.
#' @param log_file Character or NULL. Path to log file.
#' @return A data.frame with columns: plot_id, pixel_id, and one column per
#'   band name.

extract_pixels_unified <- function(raster_obj, polygons, band_names,
                                   log_file = NULL) {

  n_bands  <- terra::nlyr(raster_obj)
  n_plots  <- nrow(polygons)

  log_msg(paste0("Extracting pixels: ", n_bands, " bands x ", n_plots,
                 " plots."),
          log_file = log_file)

  # Validate band count matches expected names
  if (length(band_names) != n_bands) {
    log_msg(paste0("WARNING: Expected ", length(band_names), " bands but ",
                   "raster has ", n_bands, ". Using min(", length(band_names),
                   ", ", n_bands, ") bands."),
            level = "WARN", log_file = log_file)
    n_use <- min(length(band_names), n_bands)
    band_names  <- band_names[1:n_use]
    raster_obj  <- terra::subset(raster_obj, 1:n_use)
  }

  # Convert sf to SpatVector for terra::extract
  if (inherits(polygons, "sf")) {
    polys_vect <- terra::vect(polygons)
  } else {
    polys_vect <- polygons
  }

  # Extract -- returns data.frame with ID column + one column per band
  extracted <- terra::extract(raster_obj, polys_vect, touches = FALSE)

  if (is.null(extracted) || nrow(extracted) == 0) {
    log_msg("WARNING: No pixels extracted. Raster and polygons may not overlap.",
            level = "WARN", log_file = log_file)
    return(data.frame())
  }

  # Rename columns: first column is ID (plot index), rest are bands
  colnames(extracted)[1] <- "plot_id"
  band_col_indices <- 2:(ncol(extracted))
  if (length(band_col_indices) == length(band_names)) {
    colnames(extracted)[band_col_indices] <- band_names
  }

  # Add a unique pixel ID
  extracted$pixel_id <- seq_len(nrow(extracted))

  total_pixels <- nrow(extracted)
  pixels_per_plot <- table(extracted$plot_id)
  log_msg(paste0("Extracted ", total_pixels, " total pixels. ",
                 "Per-plot range: ", min(pixels_per_plot), " - ",
                 max(pixels_per_plot), " pixels."),
          log_file = log_file)

  return(extracted)
}


# =============================================================================
# 6. UNIFIED OUTLIER REMOVAL
# =============================================================================
#' Remove outlier pixels using a unified mask across all bands
#'
#' This function ensures that the SAME pixels are removed
#' from EVERY band.  Traditional per-band outlier removal breaks spatial
#' correspondence -- band A might keep pixel 17 while band B removes it,
#' producing statistics computed from different pixel populations.  The
#' unified mask approach:
#'
#'   Step 1: For raw band columns, flag pixels where ANY band value is NA or
#'           non-positive (reflectance must be positive for raw bands).
#'           Remove these pixels from ALL bands.
#'
#'   Step 2: For remaining pixels, compute z-scores per band within each
#'           plot.  A pixel is flagged as an outlier if |z| > threshold in
#'           ANY band.
#'
#'   Step 3: Remove all flagged pixels from ALL bands simultaneously.
#'           This creates a single boolean mask applied identically to
#'           every band, preserving multivariate pixel correspondence.
#'
#' The minimum pixel count is 30 because z-score estimates
#' are unreliable for small samples -- the sample SD is too noisy with
#' n < 30, producing erratic outlier masks.
#'
#' @param pixel_df data.frame. Output of extract_pixels_unified().
#' @param band_cols Character vector. Column names of the band values.
#' @param threshold Numeric. Z-score threshold for outlier flagging.
#'   Default is 3.0.
#' @param min_pixels Integer. Minimum pixel count per plot to apply outlier
#'   removal.  Plots with fewer pixels skip removal.  Default is 30.
#' @param log_file Character or NULL. Path to log file.
#' @return A list with components:
#'   - pixel_df: the cleaned data.frame (outliers removed)
#'   - outlier_stats: data.frame with per-plot removal statistics

remove_outliers_unified_mask <- function(pixel_df, band_cols,
                                         threshold = 3.0,
                                         min_pixels = 30L,
                                         log_file = NULL) {

  log_msg(paste0("Outlier removal: threshold=",
                 threshold, ", min_pixels=", min_pixels),
          log_file = log_file)

  # Work with data.table for performance
  dt <- data.table::as.data.table(pixel_df)
  plot_ids <- unique(dt$plot_id)

  outlier_stats_list <- vector("list", length(plot_ids))
  keep_mask <- rep(TRUE, nrow(dt))

  for (i in seq_along(plot_ids)) {
    pid <- plot_ids[i]
    idx <- which(dt$plot_id == pid)
    n_original <- length(idx)

    if (n_original == 0) {
      outlier_stats_list[[i]] <- data.frame(
        plot_id = pid, n_original = 0L, n_invalid = 0L,
        n_outlier = 0L, n_kept = 0L, pct_removed = NA_real_,
        stringsAsFactors = FALSE
      )
      next
    }

    # --- Step 1: Flag invalid pixels (NA or non-positive in ANY band) ---
    # For raw spectral bands, reflectance values must be positive.
    # A pixel with NA or <= 0 in ANY band is invalid and removed from ALL bands.
    plot_data <- dt[idx, ..band_cols]

    invalid_mask <- rep(FALSE, n_original)
    for (bc in band_cols) {
      vals <- plot_data[[bc]]
      invalid_mask <- invalid_mask | is.na(vals) | (vals <= 0)
    }
    n_invalid <- sum(invalid_mask)

    # --- Step 2: Z-score outlier detection on valid pixels ---
    n_outlier <- 0L
    outlier_mask <- rep(FALSE, n_original)  # relative to plot pixels

    valid_idx <- which(!invalid_mask)
    n_valid <- length(valid_idx)

    if (n_valid >= min_pixels) {
      # Compute z-scores per band for valid pixels
      for (bc in band_cols) {
        vals <- plot_data[[bc]][valid_idx]
        mu   <- mean(vals, na.rm = TRUE)
        s    <- sd(vals, na.rm = TRUE)
        if (!is.na(s) && s > 1e-10) {
          z <- abs((vals - mu) / s)
          # Flag pixels exceeding threshold in ANY band
          outlier_mask[valid_idx] <- outlier_mask[valid_idx] | (z > threshold)
        }
      }
      n_outlier <- sum(outlier_mask & !invalid_mask)  # only count new flags
    } else if (n_valid > 0 && n_valid < min_pixels) {
      log_msg(paste0("  Plot ", pid, ": only ", n_valid,
                     " valid pixels (< ", min_pixels,
                     "). Skipping outlier detection."),
              log_file = log_file)
    }

    # --- Step 3: Combine masks and apply uniformly ---
    remove_mask <- invalid_mask | outlier_mask
    n_removed   <- sum(remove_mask)
    n_kept      <- n_original - n_removed

    # Update the global keep mask
    keep_mask[idx[remove_mask]] <- FALSE

    pct_removed <- if (n_original > 0) {
      round(n_removed / n_original * 100, 2)
    } else {
      NA_real_
    }

    outlier_stats_list[[i]] <- data.frame(
      plot_id      = pid,
      n_original   = n_original,
      n_invalid    = n_invalid,
      n_outlier    = n_outlier,
      n_kept       = n_kept,
      pct_removed  = pct_removed,
      stringsAsFactors = FALSE
    )
  }

  # Apply the unified mask
  cleaned_df    <- as.data.frame(dt[keep_mask, ])
  outlier_stats <- do.call(rbind, outlier_stats_list)

  total_removed <- sum(!keep_mask)
  total_pixels  <- nrow(dt)
  log_msg(paste0("Outlier removal complete: removed ", total_removed, "/",
                 total_pixels, " pixels (",
                 round(total_removed / max(total_pixels, 1) * 100, 1), "%)."),
          log_file = log_file)

  return(list(pixel_df = cleaned_df, outlier_stats = outlier_stats))
}


# =============================================================================
# 7. VEGETATION INDEX COMPUTATION
# =============================================================================
#' Compute vegetation indices at pixel level
#'
#' Computes VIs from the cleaned, spatially-aligned band values.  Because
#' outlier removal used a unified mask, every band has exactly the
#' same valid pixels, so VI computation is straightforward.
#'
#' Negative VI values are NOT filtered out.  Many VIs
#' legitimately produce negative values:
#'   - NDWI < 0 indicates more NIR than green reflectance (dry vegetation)
#'   - NGRDI < 0 indicates more red than green (stressed canopy)
#'   - VARI, GLI, ExG can all be negative for non-vegetated surfaces
#' Removing negatives would introduce a positive bias and lose information.
#'
#' MSAVI uses a square root that can produce NaN if the
#' discriminant (2*NIR+1)^2 - 8*(NIR-Red) is negative.  We guard against
#' this with max(0, discriminant) before sqrt().
#'
#' Division-by-zero protection: all ratios return NA when the denominator
#' is near zero (abs(denom) < 1e-10).
#'
#' @param pixel_df data.frame. Cleaned pixel values with band columns.
#' @param band_names Character vector. Names of the band columns present.
#' @param vi_list Character vector. Names of VIs to compute.
#' @param log_file Character or NULL. Path to log file.
#' @return pixel_df with VI columns appended.

compute_vegetation_indices <- function(pixel_df, band_names, vi_list,
                                       log_file = NULL) {

  log_msg(paste0("Computing ", length(vi_list), " vegetation indices at ",
                 "pixel level."),
          log_file = log_file)

  n <- nrow(pixel_df)
  if (n == 0) return(pixel_df)

  # Helper: safe division returning NA for near-zero denominators
  safe_div <- function(num, denom) {
    ifelse(abs(denom) < 1e-10, NA_real_, num / denom)
  }

  # Extract band vectors (NULL if not present)
  get_band <- function(name) {
    if (name %in% colnames(pixel_df)) pixel_df[[name]] else NULL
  }

  NIR       <- get_band("NIR")
  Red       <- get_band("Red")
  Green     <- get_band("Green")
  Blue      <- get_band("Blue")
  Red_edge  <- get_band("Red_edge")
  Deep_blue <- get_band("Deep_blue")

  # Track which VIs were successfully computed
  computed <- character(0)
  skipped  <- character(0)

  for (vi in vi_list) {
    result <- switch(vi,

      # ---- NDVI: (NIR-Red)/(NIR+Red) ---- Rouse et al. 1974
      "NDVI" = {
        if (!is.null(NIR) && !is.null(Red)) {
          safe_div(NIR - Red, NIR + Red)
        } else NULL
      },

      # ---- GNDVI: (NIR-Green)/(NIR+Green) ---- Gitelson et al. 1996
      "GNDVI" = {
        if (!is.null(NIR) && !is.null(Green)) {
          safe_div(NIR - Green, NIR + Green)
        } else NULL
      },

      # ---- NDRE: (NIR-RE)/(NIR+RE) ---- Barnes et al. 2000
      "NDRE" = {
        if (!is.null(NIR) && !is.null(Red_edge)) {
          safe_div(NIR - Red_edge, NIR + Red_edge)
        } else NULL
      },

      # ---- GLI: (2G-R-B)/(2G+R+B) ---- Louhaichi et al. 2001
      "GLI" = {
        if (!is.null(Green) && !is.null(Red) && !is.null(Blue)) {
          safe_div(2 * Green - Red - Blue, 2 * Green + Red + Blue)
        } else NULL
      },

      # ---- NGRDI: (G-R)/(G+R) ---- Tucker 1979
      "NGRDI" = {
        if (!is.null(Green) && !is.null(Red)) {
          safe_div(Green - Red, Green + Red)
        } else NULL
      },

      # ---- SAVI: ((NIR-R)/(NIR+R+L))*1.5, L=0.5 ---- Huete 1988
      # The soil brightness correction factor L = 0.5 is the standard
      # moderate-vegetation default.  The 1.5 multiplier = (1 + L).
      "SAVI" = {
        if (!is.null(NIR) && !is.null(Red)) {
          safe_div(NIR - Red, NIR + Red + 0.5) * 1.5
        } else NULL
      },

      # ---- EVI: 2.5*(NIR-R)/(NIR+6R-7.5B+1) ---- Huete et al. 2002
      # Enhanced Vegetation Index with aerosol resistance using the blue
      # band.  The constants C1=6, C2=7.5, L=1 are from MODIS EVI.
      "EVI" = {
        if (!is.null(NIR) && !is.null(Red) && !is.null(Blue)) {
          denom <- NIR + 6 * Red - 7.5 * Blue + 1
          safe_div(NIR - Red, denom) * 2.5
        } else NULL
      },

      # ---- MSAVI: (2*NIR+1-sqrt(max(0,(2*NIR+1)^2-8*(NIR-R))))/2 ----
      # Qi et al. 1994.  Modified Soil-Adjusted Vegetation Index.
      # The discriminant (2*NIR+1)^2 - 8*(NIR-R) can be negative
      # for certain reflectance combinations (e.g., very high Red relative
      # to NIR in water bodies or shadows).  We clamp to max(0, ...)
      # before sqrt() to avoid NaN.
      "MSAVI" = {
        if (!is.null(NIR) && !is.null(Red)) {
          discriminant <- (2 * NIR + 1)^2 - 8 * (NIR - Red)
          # Guard against negative discriminant
          discriminant_safe <- pmax(0, discriminant)
          (2 * NIR + 1 - sqrt(discriminant_safe)) / 2
        } else NULL
      },

      # ---- NDWI: (G-NIR)/(G+NIR) ---- McFeeters 1996
      # Normalized Difference Water Index.  Negative values are expected
      # for dry vegetation (NIR > Green); negative values are kept.
      "NDWI" = {
        if (!is.null(Green) && !is.null(NIR)) {
          safe_div(Green - NIR, Green + NIR)
        } else NULL
      },

      # ---- SIPI: (NIR-B)/(NIR-R) ---- Penuelas et al. 1995
      # Structure Insensitive Pigment Index.  Sensitive to carotenoid/
      # chlorophyll ratio.
      "SIPI" = {
        if (!is.null(NIR) && !is.null(Blue) && !is.null(Red)) {
          safe_div(NIR - Blue, NIR - Red)
        } else NULL
      },

      # ---- MTCI: (NIR-RE)/(RE-R) ---- Dash & Curran 2004
      # MERIS Terrestrial Chlorophyll Index.  Sensitive to chlorophyll
      # content in the red edge region.
      "MTCI" = {
        if (!is.null(NIR) && !is.null(Red_edge) && !is.null(Red)) {
          safe_div(NIR - Red_edge, Red_edge - Red)
        } else NULL
      },

      # ---- CIgreen: NIR/G - 1 ---- Gitelson et al. 2003
      # Chlorophyll Index green.  The "-1" normalizes so bare soil ~ 0.
      "CIgreen" = {
        if (!is.null(NIR) && !is.null(Green)) {
          safe_div(NIR, Green) - 1
        } else NULL
      },

      # ---- CIrededge: NIR/RE - 1 ---- Gitelson et al. 2003
      # Chlorophyll Index red edge.  Analogous to CIgreen but using the
      # red edge band, which is less affected by atmospheric interference.
      "CIrededge" = {
        if (!is.null(NIR) && !is.null(Red_edge)) {
          safe_div(NIR, Red_edge) - 1
        } else NULL
      },

      # ---- ARVI: (NIR-(2R-B))/(NIR+(2R-B)) ---- Kaufman & Tanre 1992
      # Atmospherically Resistant Vegetation Index.  Uses the blue band
      # to correct for atmospheric scattering.
      "ARVI" = {
        if (!is.null(NIR) && !is.null(Red) && !is.null(Blue)) {
          rb <- 2 * Red - Blue
          safe_div(NIR - rb, NIR + rb)
        } else NULL
      },

      # ---- VARI: (G-R)/(G+R-B) ---- Gitelson et al. 2002
      # Visible Atmospherically Resistant Index.  Uses only visible bands.
      "VARI" = {
        if (!is.null(Green) && !is.null(Red) && !is.null(Blue)) {
          safe_div(Green - Red, Green + Red - Blue)
        } else NULL
      },

      # ---- OSAVI: (NIR-R)/(NIR+R+0.16) ---- Rondeaux et al. 1996
      # Optimized Soil-Adjusted Vegetation Index.  L = 0.16 is optimized
      # to minimize soil background effects across a range of soil types.
      "OSAVI" = {
        if (!is.null(NIR) && !is.null(Red)) {
          safe_div(NIR - Red, NIR + Red + 0.16)
        } else NULL
      },

      # ---- TGI: -0.5*((670-480)*(R-G)-(670-550)*(R-B)) ---- Hunt et al. 2013
      # Triangular Greenness Index.  The wavelength constants (670, 480, 550 nm)
      # correspond to the red, blue, and green band centers respectively.
      # The formula computes the area of a triangle in reflectance-wavelength
      # space.  Negative values are valid (non-green surfaces).
      "TGI" = {
        if (!is.null(Red) && !is.null(Green) && !is.null(Blue)) {
          -0.5 * ((670 - 480) * (Red - Green) - (670 - 550) * (Red - Blue))
        } else NULL
      },

      # ---- ExG: 2*g - r - b ---- Woebbecke et al. 1995
      # Excess Green Index.  Uses NORMALIZED color coordinates:
      #   r = R/(R+G+B), g = G/(R+G+B), b = B/(R+G+B)
      # This normalization removes brightness variation, isolating the
      # green chromatic signal.  The normalized values r+g+b = 1 by
      # construction.
      "ExG" = {
        if (!is.null(Red) && !is.null(Green) && !is.null(Blue)) {
          total <- Red + Green + Blue
          # Avoid division by zero for black pixels
          r_norm <- safe_div(Red, total)
          g_norm <- safe_div(Green, total)
          b_norm <- safe_div(Blue, total)
          2 * g_norm - r_norm - b_norm
        } else NULL
      },

      # ---- RGRI: R/G ---- Gamon et al. 1999
      # Red:Green Ratio Index.  Simple ratio sensitive to anthocyanin
      # content and leaf senescence.
      "RGRI" = {
        if (!is.null(Red) && !is.null(Green)) {
          safe_div(Red, Green)
        } else NULL
      },

      # Default: unknown VI
      {
        log_msg(paste0("Unknown VI requested: '", vi, "'. Skipping."),
                level = "WARN", log_file = log_file)
        NULL
      }
    )  # end switch

    if (!is.null(result)) {
      pixel_df[[vi]] <- result
      computed <- c(computed, vi)
    } else {
      skipped <- c(skipped, vi)
    }
  }

  log_msg(paste0("VIs computed: ", length(computed), "/", length(vi_list),
                 " (", paste(computed, collapse = ", "), ")"),
          log_file = log_file)
  if (length(skipped) > 0) {
    log_msg(paste0("VIs skipped (missing bands): ",
                   paste(skipped, collapse = ", ")),
            level = "WARN", log_file = log_file)
  }

  return(pixel_df)
}


# =============================================================================
# 8. VI OUTLIER REMOVAL
# =============================================================================
#' Single-pass outlier removal on vegetation index values
#'
#' VIs are computed from already-cleaned band values (outliers
#' removed at the band level by the unified mask).  This function applies
#' ONE additional pass of z-score outlier removal on VI values per plot.
#' This is "single-pass" -- NOT double removal.  The band-level removal
#' (Step 6) handled spatial outliers in reflectance space; this step
#' handles distributional outliers in VI space (e.g., a pixel at a plot
#' edge that has valid reflectance but produces an extreme VI ratio).
#'
#' We do NOT remove non-positive VI values.  Negative NDWI, NGRDI,
#' VARI etc. are physically valid and carry information.  Only z-score
#' outliers are removed.
#'
#' @param pixel_df data.frame. Pixel data with VI columns.
#' @param vi_cols Character vector. Names of VI columns to clean.
#' @param threshold Numeric. Z-score threshold.  Default 3.0.
#' @param min_pixels Integer. Minimum pixels per plot to apply removal.
#' @return data.frame with outlier VI values set to NA (not row-removed,
#'   because different VIs may have different outliers at this stage).

remove_vi_outliers <- function(pixel_df, vi_cols, threshold = 3.0,
                               min_pixels = 30L) {

  dt <- data.table::as.data.table(pixel_df)
  plot_ids <- unique(dt$plot_id)

  for (pid in plot_ids) {
    idx <- which(dt$plot_id == pid)
    n   <- length(idx)

    if (n < min_pixels) next

    for (vc in vi_cols) {
      vals <- dt[[vc]][idx]
      valid <- !is.na(vals)

      if (sum(valid) < min_pixels) next

      mu <- mean(vals[valid])
      s  <- sd(vals[valid])

      if (is.na(s) || s < 1e-10) next

      z <- abs((vals - mu) / s)
      # Set outlier VI values to NA (preserve the row for other VIs)
      outlier_idx <- idx[which(valid & z > threshold)]
      if (length(outlier_idx) > 0) {
        data.table::set(dt, i = outlier_idx, j = vc, value = NA_real_)
      }
    }
  }

  return(as.data.frame(dt))
}


# =============================================================================
# 9. PLOT-LEVEL STATISTICS
# =============================================================================
#' Compute 16 summary statistics per plot per feature column
#'
#' For each plot and each feature (band or VI), computes:
#'   - Mean, Median: central tendency
#'   - SD, CV: spread (CV = SD/Mean, protected against near-zero mean)
#'   - Min, Max, Range: extremes
#'   - Skewness: asymmetry (e1071::skewness, type=2, sample-corrected)
#'   - Kurtosis: tailedness (e1071::kurtosis, type=2, EXCESS kurtosis so
#'     normal = 0).  Documented to avoid confusion with Pearson (normal = 3).
#'   - P10, P25, P75, P90: quantile percentiles
#'   - IQR: interquartile range (P75 - P25)
#'   - PixelCount: number of non-NA values used
#'   - Pixels_Removed_Pct: percentage of pixels removed (from outlier stats)
#'
#' Skewness and kurtosis require n >= 3 to be meaningful; returns NA otherwise.
#'
#' @param pixel_df data.frame. Cleaned pixel data with band and VI columns.
#' @param feature_cols Character vector. Column names to summarize.
#' @param outlier_stats data.frame. Per-plot outlier removal statistics
#'   (from remove_outliers_unified_mask).
#' @param log_file Character or NULL. Path to log file.
#' @return data.frame with one row per plot, columns named
#'   {feature}_{statistic}.

compute_plot_statistics <- function(pixel_df, feature_cols, outlier_stats,
                                    log_file = NULL) {

  log_msg(paste0("Computing ", length(EXTRACTION_CONFIG$statistics),
                 " statistics for ", length(feature_cols), " features."),
          log_file = log_file)

  plot_ids <- sort(unique(pixel_df$plot_id))
  ktype    <- EXTRACTION_CONFIG$kurtosis_e1071_type
  stype    <- EXTRACTION_CONFIG$skewness_e1071_type

  # Pre-allocate result list
  results_list <- vector("list", length(plot_ids))

  for (i in seq_along(plot_ids)) {
    pid       <- plot_ids[i]
    plot_data <- pixel_df[pixel_df$plot_id == pid, , drop = FALSE]

    # Get removal percentage from outlier stats
    pct_removed <- NA_real_
    if (!is.null(outlier_stats) && pid %in% outlier_stats$plot_id) {
      pct_removed <- outlier_stats$pct_removed[outlier_stats$plot_id == pid]
    }

    row <- list(plot_id = pid)

    for (feat in feature_cols) {
      vals <- plot_data[[feat]]
      vals <- vals[!is.na(vals)]
      n    <- length(vals)

      prefix <- feat

      if (n == 0) {
        # All NA -- return NA for everything
        row[[paste0(prefix, "_Mean")]]     <- NA_real_
        row[[paste0(prefix, "_Median")]]   <- NA_real_
        row[[paste0(prefix, "_SD")]]       <- NA_real_
        row[[paste0(prefix, "_CV")]]       <- NA_real_
        row[[paste0(prefix, "_Min")]]      <- NA_real_
        row[[paste0(prefix, "_Max")]]      <- NA_real_
        row[[paste0(prefix, "_Range")]]    <- NA_real_
        row[[paste0(prefix, "_Skewness")]] <- NA_real_
        row[[paste0(prefix, "_Kurtosis")]] <- NA_real_
        row[[paste0(prefix, "_P10")]]      <- NA_real_
        row[[paste0(prefix, "_P25")]]      <- NA_real_
        row[[paste0(prefix, "_P75")]]      <- NA_real_
        row[[paste0(prefix, "_P90")]]      <- NA_real_
        row[[paste0(prefix, "_IQR")]]      <- NA_real_
        row[[paste0(prefix, "_PixelCount")]]        <- 0L
        row[[paste0(prefix, "_Pixels_Removed_Pct")]] <- pct_removed
        next
      }

      mu  <- mean(vals)
      s   <- sd(vals)
      q   <- quantile(vals, probs = c(0.10, 0.25, 0.50, 0.75, 0.90),
                       names = FALSE)

      row[[paste0(prefix, "_Mean")]]   <- mu
      row[[paste0(prefix, "_Median")]] <- q[3]
      row[[paste0(prefix, "_SD")]]     <- s
      # CV: coefficient of variation.  Guard against near-zero mean to
      # avoid inflated / infinite CV.  Use abs(mean) > 1e-6 threshold.
      row[[paste0(prefix, "_CV")]]     <- if (!is.na(s) && abs(mu) > 1e-6) {
                                            s / abs(mu)
                                          } else NA_real_
      row[[paste0(prefix, "_Min")]]    <- min(vals)
      row[[paste0(prefix, "_Max")]]    <- max(vals)
      row[[paste0(prefix, "_Range")]]  <- max(vals) - min(vals)

      # Skewness and kurtosis require n >= 3 for meaningful estimates
      if (n >= 3) {
        row[[paste0(prefix, "_Skewness")]] <- e1071::skewness(vals, type = stype)
        # e1071::kurtosis(type=2) returns EXCESS kurtosis (normal = 0)
        row[[paste0(prefix, "_Kurtosis")]] <- e1071::kurtosis(vals, type = ktype)
      } else {
        row[[paste0(prefix, "_Skewness")]] <- NA_real_
        row[[paste0(prefix, "_Kurtosis")]] <- NA_real_
      }

      row[[paste0(prefix, "_P10")]]  <- q[1]
      row[[paste0(prefix, "_P25")]]  <- q[2]
      row[[paste0(prefix, "_P75")]]  <- q[4]
      row[[paste0(prefix, "_P90")]]  <- q[5]
      row[[paste0(prefix, "_IQR")]]  <- q[4] - q[2]

      row[[paste0(prefix, "_PixelCount")]]        <- n
      row[[paste0(prefix, "_Pixels_Removed_Pct")]] <- pct_removed
    }

    results_list[[i]] <- as.data.frame(row, stringsAsFactors = FALSE)
  }

  result_df <- do.call(rbind, results_list)
  log_msg(paste0("Statistics computed: ", nrow(result_df), " plots x ",
                 ncol(result_df), " columns."),
          log_file = log_file)

  return(result_df)
}


# =============================================================================
# 10. QC REPORT GENERATION
# =============================================================================
#' Generate quality-control report for extraction results
#'
#' Flags plots with a high share of removed pixels, too few valid pixels,
#' or a mean NDVI outside the expected range, and writes the flags and the
#' per-plot outlier statistics to CSV.
#'
#' @param outlier_stats data.frame. Per-plot outlier removal stats.
#' @param plot_stats data.frame. Per-plot summary statistics.
#' @param output_dir Character. Directory to write QC CSVs.
#' @param date_label Character. Label for this date (used in filenames).
#' @param log_file Character or NULL. Path to log file.
#' @return A data.frame of QC flags (one row per plot).

generate_qc_report <- function(outlier_stats, plot_stats, output_dir,
                                date_label = "", log_file = NULL) {

  log_msg("Generating QC report.",
          log_file = log_file)
  ensure_dir(output_dir)

  qc_thresholds <- EXTRACTION_CONFIG$qc

  # --- Build QC flags ---

  qc_df <- data.frame(
    plot_id = outlier_stats$plot_id,
    n_original = outlier_stats$n_original,
    n_kept = outlier_stats$n_kept,
    pct_removed = outlier_stats$pct_removed,
    stringsAsFactors = FALSE
  )

  # Flag 1: Excessive pixel removal (> 20% by default)
  qc_df$flag_high_removal <- !is.na(qc_df$pct_removed) &
    qc_df$pct_removed > qc_thresholds$max_removal_pct

  # Flag 2: Too few valid pixels remaining
  qc_df$flag_low_pixels <- !is.na(qc_df$n_kept) &
    qc_df$n_kept < qc_thresholds$min_valid_pixels

  # Flag 3: NDVI range check (if NDVI stats are available)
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

  # Combined flag: any issue
  qc_df$flag_any <- qc_df$flag_high_removal | qc_df$flag_low_pixels |
    qc_df$flag_ndvi_suspect

  # Summary
  n_flagged <- sum(qc_df$flag_any)
  n_total   <- nrow(qc_df)
  log_msg(paste0("QC: ", n_flagged, "/", n_total, " plots flagged (",
                 sum(qc_df$flag_high_removal), " high removal, ",
                 sum(qc_df$flag_low_pixels), " low pixels, ",
                 sum(qc_df$flag_ndvi_suspect), " suspect NDVI)."),
          log_file = log_file)

  # Write QC CSVs
  qc_file <- file.path(output_dir,
                        paste0("qc_satellite_", date_label, ".csv"))
  utils::write.csv(qc_df, qc_file, row.names = FALSE)
  log_msg(paste0("QC report written to: ", qc_file), log_file = log_file)

  # Write outlier stats
  stats_file <- file.path(output_dir,
                           paste0("outlier_stats_satellite_", date_label, ".csv"))
  utils::write.csv(outlier_stats, stats_file, row.names = FALSE)

  return(qc_df)
}


# =============================================================================
# 11. SINGLE-FOLDER ORCHESTRATOR
# =============================================================================
#' Process one satellite date-folder for one field
#'
#' Orchestrates the full extraction pipeline for a single field/date
#' combination.  Finds the .tif and .shp files in the folder,
#' runs all processing steps, and returns the results data.frame.
#'
#' @param field Character. Field code ("SF" or "EF").
#' @param date_folder Character. Name of the date folder.
#' @param config List. The EXTRACTION_CONFIG list.
#' @param log_file Character or NULL. Path to log file.
#' @return data.frame of plot-level statistics, or NULL on failure.

process_satellite_folder <- function(field, date_folder, config, log_file = NULL) {

  folder_path <- file.path(config$ortho_base_path, field, "Satellite", date_folder)
  log_msg(paste0("=== Processing: ", field, "/Satellite/", date_folder, " ==="),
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

  tif_file <- tif_files[1]
  shp_file <- shp_files[1]
  if (length(tif_files) > 1) {
    log_msg(paste0("Multiple .tif files found. Using: ", basename(tif_file)),
            level = "WARN", log_file = log_file)
  }

  # ---- Load data -------------------------------------------------------------
  log_msg(paste0("Loading raster: ", basename(tif_file)), log_file = log_file)
  raster_obj <- terra::rast(tif_file)

  log_msg(paste0("Loading shapefile: ", basename(shp_file)), log_file = log_file)
  polygons <- sf::st_read(shp_file, quiet = TRUE)

  log_msg(paste0("Raster: ", terra::nlyr(raster_obj), " bands, ",
                 terra::ncol(raster_obj), "x", terra::nrow(raster_obj),
                 " pixels, res=", paste(round(terra::res(raster_obj), 4),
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

  # ---- Step 3: Band configuration ----------------------------------
  band_names <- determine_band_config(date_folder, log_file)

  # ---- CHECKPOINT: Check band count matches config -------------------------
  n_raster_bands <- terra::nlyr(raster_obj)
  if (n_raster_bands != length(band_names)) {
    stop("BAND COUNT MISMATCH: Raster has ", n_raster_bands,
         " bands but band config specifies ", length(band_names),
         " (", paste(band_names, collapse = ", "), "). ",
         "Check satellite_band_configs in 00_config_extraction.R ",
         "or verify the correct TIF file is being loaded.")
  }
  expected_sat_bands <- c("Deep_blue", "Blue", "Green", "Red", "Red_edge", "NIR")
  missing_bands <- setdiff(expected_sat_bands, band_names)
  if (length(missing_bands) > 0) {
    stop("MISSING BANDS: The following expected satellite bands are not in ",
         "the config: ", paste(missing_bands, collapse = ", "), ". ",
         "Config returned: ", paste(band_names, collapse = ", "))
  }
  log_msg(paste0("CHECKPOINT PASSED: All ", length(expected_sat_bands),
                 " expected bands present in config."),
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
  validate_band_assignment(pixel_df, band_names, log_file = log_file)

  # ---- Step 7: Compute vegetation indices ----------------------
  pixel_df <- compute_vegetation_indices(pixel_df, band_names,
                                         config$satellite_vi_list, log_file)

  # ---- Step 8: Single-pass VI outlier removal ----------------------
  vi_cols_present <- intersect(config$satellite_vi_list, colnames(pixel_df))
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
  plot_stats$Platform <- "Satellite"
  plot_stats$Date     <- date_folder
  plot_stats$Source_TIF <- basename(tif_file)

  # ---- Step 10: QC report -----------------------------------------
  qc_dir    <- file.path(config$qc_output_dir, field, "Satellite")
  date_label <- paste0(field, "_", gsub("[^a-zA-Z0-9]", "_", date_folder))
  generate_qc_report(outlier_stats, plot_stats, qc_dir, date_label, log_file)

  log_msg(paste0("Completed: ", field, "/Satellite/", date_folder,
                 " -> ", nrow(plot_stats), " plots, ",
                 ncol(plot_stats), " columns."),
          log_file = log_file)

  return(plot_stats)
}


# =============================================================================
# 12. MASTER PROCESSOR
# =============================================================================
#' Process all satellite folders for all fields
#'
#' Finds all date-folders under data/orthomosaics/{field}/Satellite/,
#' processes each sequentially, and saves per-date CSVs to
#' data/extracted/Satellite/.  Also creates a combined master CSV.
#'
#' @param config List. The EXTRACTION_CONFIG list.
#' @return Invisible NULL.  Results are written to disk.

process_all_satellite <- function(config) {

  start_time <- Sys.time()
  log_msg("========================================", log_file = LOG_FILE)
  log_msg("  SATELLITE EXTRACTION - MASTER RUN", log_file = LOG_FILE)
  log_msg("========================================", log_file = LOG_FILE)

  # Create output directories
  sat_output_dir <- file.path(config$output_dir, "Satellite")
  ensure_dir(sat_output_dir)

  # Pre-count total date folders for progress bar
  total_folders <- 0L
  for (f in config$fields) {
    sp <- file.path(config$ortho_base_path, f, "Satellite")
    if (dir.exists(sp)) {
      total_folders <- total_folders +
        length(list.dirs(sp, recursive = FALSE, full.names = FALSE))
    }
  }
  log_msg(paste0("Total satellite date folders to process: ", total_folders),
          log_file = LOG_FILE)

  pb <- txtProgressBar(min = 0, max = max(total_folders, 1L), style = 3)
  folder_counter <- 0L

  all_results <- list()
  result_idx  <- 0L

  for (field in config$fields) {
    sat_path <- file.path(config$ortho_base_path, field, "Satellite")

    if (!dir.exists(sat_path)) {
      log_msg(paste0("Satellite directory not found: ", sat_path,
                     ". Skipping field ", field, "."),
              level = "WARN", log_file = LOG_FILE)
      next
    }

    # Find date folders
    date_folders <- list.dirs(sat_path, recursive = FALSE, full.names = FALSE)
    if (length(date_folders) == 0) {
      log_msg(paste0("No date folders in: ", sat_path),
              level = "WARN", log_file = LOG_FILE)
      next
    }

    log_msg(paste0("Field ", field, ": found ", length(date_folders),
                   " satellite date folder(s): ",
                   paste(date_folders, collapse = ", ")),
            log_file = LOG_FILE)

    for (date_folder in date_folders) {
      result <- safe_tryCatch(
        process_satellite_folder(field, date_folder, config, LOG_FILE),
        context = paste0(field, "/Satellite/", date_folder),
        log_file = LOG_FILE
      )

      if (!is.null(result) && nrow(result) > 0) {
        result_idx <- result_idx + 1L
        all_results[[result_idx]] <- result

        # Save per-date CSV
        date_file <- file.path(
          sat_output_dir,
          paste0("satellite_", field, "_",
                 gsub("[^a-zA-Z0-9]", "_", date_folder), ".csv")
        )
        utils::write.csv(result, date_file, row.names = FALSE)
        log_msg(paste0("Saved: ", date_file), log_file = LOG_FILE)
      }

      folder_counter <- folder_counter + 1L
      setTxtProgressBar(pb, folder_counter)
    }
  }

  close(pb)

  # Combine all results into a master CSV
  if (length(all_results) > 0) {
    # Harmonize column names across dates (some may have different VIs)
    all_cols <- unique(unlist(lapply(all_results, colnames)))
    for (i in seq_along(all_results)) {
      missing_cols <- setdiff(all_cols, colnames(all_results[[i]]))
      for (mc in missing_cols) {
        all_results[[i]][[mc]] <- NA
      }
      all_results[[i]] <- all_results[[i]][, all_cols, drop = FALSE]
    }

    master_df <- do.call(rbind, all_results)
    master_file <- file.path(sat_output_dir, "satellite_all_combined.csv")
    utils::write.csv(master_df, master_file, row.names = FALSE)
    log_msg(paste0("Master satellite CSV: ", master_file, " (",
                   nrow(master_df), " rows x ", ncol(master_df), " cols)"),
            log_file = LOG_FILE)
  } else {
    log_msg("WARNING: No satellite extraction results produced.",
            level = "WARN", log_file = LOG_FILE)
  }

  elapsed <- as.numeric(difftime(Sys.time(), start_time, units = "secs"))
  log_msg(paste0("Satellite extraction complete in ",
                 format_duration(elapsed), "."),
          log_file = LOG_FILE)

  invisible(NULL)
}


# =============================================================================
# MAIN EXECUTION
# =============================================================================
# Guard: only run when this script is executed directly, not when sourced
# by another script (e.g., 00b_extract_uav.R sources this file to reuse
# its functions without running the satellite extraction).
# The guard checks for a flag variable set by consuming scripts before
# they source this file.

if (!exists(".SOURCED_FOR_FUNCTIONS_ONLY") || !isTRUE(.SOURCED_FOR_FUNCTIONS_ONLY)) {
  log_msg("Starting satellite pixel extraction...", log_file = LOG_FILE)
  process_all_satellite(EXTRACTION_CONFIG)
  log_msg("=== Satellite Pixel Extraction Finished ===", log_file = LOG_FILE)
}
