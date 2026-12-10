###############################################################################
#                                                                             #
#   Soybean Remote Sensing Pipeline -- Extraction-Specific Configuration      #
#                                                                             #
#   Defines all parameters specific to the pixel-extraction stage:            #
#   orthomosaic paths, band configurations per platform/date, vegetation      #
#   index lists, summary statistics, and outlier-removal settings.            #
#                                                                             #
#   This file is sourced AFTER config/config.R and inherits PROJECT_ROOT      #
#   and CONFIG.  It adds an EXTRACTION_CONFIG list that extraction scripts    #
#   read instead of hard-coding any thresholds or paths.                      #
#                                                                             #
#   Safeguards:                                                               #
#     Unified outlier mask (params defined here)                              #
#     Satellite band configurations by date                                   #
#     Single-pass VI outlier removal params                                   #
#     Edge buffer parameter                                                   #
#                                                                             #
#   Author:  Bishal G. Tamang                                                 #
#                                                                             #
###############################################################################


# ---- Guard: CONFIG and PROJECT_ROOT must already exist ----------------------
if (!exists("PROJECT_ROOT")) {
  stop("[00_config_extraction] PROJECT_ROOT not found. ",
       "Source config/config.R before this file.", call. = FALSE)
}
if (!exists("CONFIG")) {
  stop("[00_config_extraction] CONFIG not found. ",
       "Source config/config.R before this file.", call. = FALSE)
}


###############################################################################
# EXTRACTION_CONFIG LIST                                                      #
###############################################################################

EXTRACTION_CONFIG <- list(

  # ===========================================================================
  # 1. INPUT PATHS
  # ===========================================================================
  # Base path to orthomosaic GeoTIFFs, organized as:
  #   data/orthomosaics/{Field}/{Platform}/{date_folder}/
  # Each date_folder contains one or more .tif files at the top level and a
  # Grid_files/ subdirectory holding the plot boundary shapefile (.shp + sidecar
  # files).  UAV folders have both Orthomosaic.data.tif (multispectral) and
  # Orthomosaic.rgb.tif (visible); the extraction script selects the data TIF.

  ortho_base_path = file.path(PROJECT_ROOT, "data", "orthomosaics"),

  # ===========================================================================
  # 2. FIELDS AND PLATFORMS
  # ===========================================================================
  # SF = SoyFACE (40.05°N, 88.24°W)
  # EF = Energy Farm (40.06°N, 88.19°W)
  # UAV = DJI Mavic 3 Multispectral (Green 560nm, Red 650nm, RE 730nm, NIR 860nm)
  # Satellite = Pléiades Neo 6-band (Airbus)


  fields    = c("SF", "EF"),
  platforms = c("UAV", "Satellite"),

  # ===========================================================================
  # 3. SATELLITE BAND CONFIGURATIONS
  # ===========================================================================
  # Pléiades Neo band ordering changed during the 2024 season.
  # Early-season imagery (July 1 and July 26) uses one ordering; all later
  # dates use the standard ordering.
  #
  # Band assignment is date-dependent.  We match on the
  # date code embedded in the folder name.  The extraction script validates
  # assignments with an NDVI sanity check (see validate_band_assignment).
  #
  # "early" dates: folder names containing "7-1-24" or "7-26-24"
  # "late" dates:  all other acquisition dates

  satellite_band_configs = list(

    early = list(
      # Dates that match this config (exact patterns with word-boundary logic)
      date_patterns = c("7-1-24", "7-26-24"),
      # Band position -> spectral name
      band_names = c(
        "Red",       # Band 1
        "Green",     # Band 2
        "Blue",      # Band 3
        "NIR",       # Band 4
        "Red_edge",  # Band 5
        "Deep_blue"  # Band 6
      )
    ),

    late = list(
      # Default config for all dates not matched by "early"
      date_patterns = NULL,  # catch-all
      band_names = c(
        "Deep_blue",  # Band 1
        "Blue",       # Band 2
        "Green",      # Band 3
        "Red",        # Band 4
        "Red_edge",   # Band 5
        "NIR"         # Band 6
      )
    )
  ),

  # ===========================================================================
  # 4. UAV BAND CONFIGURATION
  # ===========================================================================
  # UAV sensor: DJI Mavic 3 Multispectral with 4 spectral bands (no Blue).
  # Bands: Green (560nm), Red (650nm), Red Edge (730nm), NIR (860nm).
  # Band names are read from raster metadata at runtime using terra::names().
  # This fallback list is used only if metadata is missing or unrecognizable.

  uav_band_fallback = c("Green", "Red", "Red_edge", "NIR"),

  # ===========================================================================
  # 5. VEGETATION INDEX LISTS
  # ===========================================================================
  # The satellite has 6 bands (including Blue and Deep_blue), so all 19 VIs
  # are available.  The UAV (DJI Mavic 3M) has no blue band, which some
  # indices need, so the UAV uses a 12-index subset.
  #
  # Each VI is computed at the pixel level from cleaned band values.
  # Negative VI values are NOT removed -- they are physically valid
  # for many indices (e.g., NDWI < 0 means more NIR than green reflectance).

  satellite_vi_list = c(
    "NDVI",       # Rouse et al. 1974
    "GNDVI",      # Gitelson et al. 1996
    "NDRE",       # Barnes et al. 2000
    "GLI",        # Louhaichi et al. 2001
    "NGRDI",      # Tucker 1979
    "SAVI",       # Huete 1988
    "EVI",        # Huete et al. 2002
    "MSAVI",      # Qi et al. 1994
    "NDWI",       # McFeeters 1996
    "SIPI",       # Penuelas et al. 1995
    "MTCI",       # Dash & Curran 2004
    "CIgreen",    # Gitelson et al. 2003
    "CIrededge",  # Gitelson et al. 2003
    "ARVI",       # Kaufman & Tanre 1992
    "VARI",       # Gitelson et al. 2002
    "OSAVI",      # Rondeaux et al. 1996
    "TGI",        # Hunt et al. 2013
    "ExG",        # Woebbecke et al. 1995
    "RGRI"        # Gamon et al. 1999
  ),

  uav_vi_list = c(
    "NDVI",       # Rouse et al. 1974
    "GNDVI",      # Gitelson et al. 1996
    "NDRE",       # Barnes et al. 2000
    "NGRDI",      # Tucker 1979
    "SAVI",       # Huete 1988
    "MSAVI",      # Qi et al. 1994
    "NDWI",       # McFeeters 1996
    "MTCI",       # Dash & Curran 2004
    "CIgreen",    # Gitelson et al. 2003
    "CIrededge",  # Gitelson et al. 2003
    "OSAVI",      # Rondeaux et al. 1996
    "RGRI"        # Gamon et al. 1999
  ),

  # ===========================================================================
  # 6. SUMMARY STATISTICS
  # ===========================================================================
  # Computed per plot for each band and each vegetation index.
  # 16 statistics capturing central tendency, spread, shape, and QC metrics.
  #
  # Kurtosis convention: e1071::kurtosis(type=2) computes EXCESS kurtosis
  # (Fischer definition), where a normal distribution has kurtosis = 0.
  # This is the SAS/SPSS default and avoids confusion with the Pearson
  # definition (normal = 3).
  # Reference: Joanes & Gill (1998), The Statistician, 47(1), 183-189.

  statistics = c(
    "Mean", "Median",
    "SD", "CV",
    "Min", "Max", "Range",
    "Skewness", "Kurtosis",
    "P10", "P25", "P75", "P90",
    "IQR",
    "PixelCount", "Pixels_Removed_Pct"
  ),

  kurtosis_e1071_type = 2L,
  skewness_e1071_type = 2L,

  # ===========================================================================
  # 7. OUTLIER REMOVAL PARAMETERS
  # ===========================================================================
  # Unified outlier mask across all bands.
  # A pixel is removed from ALL bands if it is an outlier in ANY band.
  # This preserves spatial correspondence -- every band has exactly the
  # same set of valid pixels per plot.
  #
  # Method: z-score based.  For each plot, compute per-band z-scores.
  # A pixel is flagged if |z| > threshold in any band.  All flagged pixels
  # are removed from all bands simultaneously.
  #
  # For VI columns, outlier removal is single-pass (not double).
  # VIs are computed from already-cleaned band values, so only one round
  # of outlier removal is applied to VI values.

  outlier = list(
    method       = "unified_mask",
    threshold    = 3.0,
    # Minimum pixel count BEFORE outlier removal.  If a plot has fewer than
    # this many pixels, outlier removal is SKIPPED (all pixels kept).
    # The minimum is 30 because z-score estimates are unreliable for small n:
    # with n < 30 the sample SD is too noisy and the masks become erratic.
    min_pixels   = 30L
  ),

  # ===========================================================================
  # 8. EDGE BUFFER
  # ===========================================================================
  # Optional negative buffer to erode polygon edges before
  # extraction.  This removes mixed pixels at plot boundaries where the
  # sensor footprint overlaps adjacent plots or bare soil.
  #
  # Set to NULL to disable (default).  Set to a positive number (meters)
  # to enable.  For example, 0.5 applies a 50 cm inward buffer.
  # Polygons that become empty after buffering are flagged and excluded.

  edge_buffer_m = NULL,

  # ===========================================================================
  # 9. OUTPUT DIRECTORIES
  # ===========================================================================
  # Extracted CSVs are saved per-platform under data/extracted/.
  # QC reports and logs go to outputs/extraction/.

  output_dir     = file.path(PROJECT_ROOT, "data", "extracted"),
  qc_output_dir  = file.path(PROJECT_ROOT, "outputs", "extraction"),
  log_dir        = file.path(PROJECT_ROOT, "outputs", "logs"),

  # ===========================================================================
  # 10. QC THRESHOLDS
  # ===========================================================================
  # Plots exceeding these thresholds are flagged in the QC report.

  qc = list(
    max_removal_pct = 20.0,   # Flag if > 20% of pixels were removed
    min_valid_pixels = 30L,   # Flag if fewer than 30 valid pixels remain
    ndvi_range = c(0.2, 0.9)  # Expected NDVI median range for growing season
  )
)


# ---- Validation -------------------------------------------------------------
local({
  ec <- EXTRACTION_CONFIG

  # Check VI list lengths
  if (length(ec$satellite_vi_list) != 19L) {
    warning("[00_config_extraction] Expected 19 satellite VIs, got ",
            length(ec$satellite_vi_list), call. = FALSE)
  }
  if (length(ec$uav_vi_list) != 12L) {
    warning("[00_config_extraction] Expected 12 UAV VIs, got ",
            length(ec$uav_vi_list), call. = FALSE)
  }

  # Check statistics list length
  if (length(ec$statistics) != 16L) {
    warning("[00_config_extraction] Expected 16 statistics, got ",
            length(ec$statistics), call. = FALSE)
  }

  # Check outlier threshold is positive
  if (ec$outlier$threshold <= 0) {
    stop("[00_config_extraction] outlier$threshold must be positive, got ",
         ec$outlier$threshold, call. = FALSE)
  }

  # Check edge buffer is NULL or positive
  if (!is.null(ec$edge_buffer_m) && ec$edge_buffer_m <= 0) {
    stop("[00_config_extraction] edge_buffer_m must be NULL or positive, got ",
         ec$edge_buffer_m, call. = FALSE)
  }

  message("[00_config_extraction] Extraction config loaded: ",
          length(ec$satellite_vi_list), " satellite VIs, ",
          length(ec$uav_vi_list), " UAV VIs, ",
          length(ec$statistics), " statistics, ",
          "outlier threshold = ", ec$outlier$threshold)
})
