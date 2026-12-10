###############################################################################
#                                                                             #
#   Soybean Remote Sensing Pipeline -- Central Configuration File             #
#                                                                             #
#   Settings of the pipeline in the CONFIG list: paths, data definitions,     #
#   preprocessing, data splitting, model grids, stacking, site transfer,      #
#   learning curves and seeds.  The scripts source this file and read from    #
#   CONFIG; the extraction settings are in                                    #
#   00_image_processing/00_config_extraction.R.                               #
#                                                                             #
#   Author:  Bishal G. Tamang                                                 #
#                                                                             #
###############################################################################


# ---- Resolve project root -------------------------------------------------
# The project root is the directory that contains this config/ folder.
# We derive it dynamically so the pipeline works regardless of working
# directory.  All other paths are built relative to PROJECT_ROOT.

PROJECT_ROOT <- tryCatch({
  normalizePath(
    file.path(dirname(sys.frame(1)$ofile), ".."),
    winslash = "/",
    mustWork = FALSE
  )
}, error = function(e) {
  # Interactive / RStudio "Run" mode: sys.frame(1) is not available
  normalizePath(getwd(), winslash = "/", mustWork = FALSE)
})

# Fallback: if the resolved path doesn't exist, use working directory.
if (!dir.exists(PROJECT_ROOT)) {
  PROJECT_ROOT <- normalizePath(getwd(), winslash = "/", mustWork = FALSE)
}


###############################################################################
# CONFIG LIST                                                                 #
###############################################################################

CONFIG <- list(

  # ===========================================================================
  # 1. PROJECT METADATA
  # ===========================================================================
  # Informational fields; they are saved with the configuration snapshot in
  # each result RDS file.

  project = list(
    name    = "Soybean Remote Sensing Pipeline",
    author  = "Bishal G. Tamang"
  ),

  # ===========================================================================
  # 2. PATHS
  # ===========================================================================
  # All paths are built with file.path() using forward slashes for cross-
  # platform safety.  Downstream scripts should NEVER construct paths with
  # paste() or hard-coded separators; always reference CONFIG$paths$<name>.
  #
  # Directory layout
  # ----------------
  #   data/
  #     orthomosaics/         <- raw GeoTIFF orthomosaics (UAV & satellite)
  #     metadata/             <- experimental design tables (plots, LAI dates)
  #     extracted/            <- per-plot spectral statistics (step 00)
  #     processed/            <- harmonized tables (step 01)
  #     model_inputs/         <- feature tables of steps 04 and 05
  #   outputs/
  #     extraction/           <- extraction QC reports (step 00)
  #     single_date/          <- single-date models of peak LAI and yield
  #     sampling_date/        <- models of the LAI measured on each sampling date
  #     growth_stage_windows/ <- growth-stage window models
  #     growth_stage_means/   <- base learners and stack on growth-stage means
  #     whole_season/         <- the same on whole-season statistics
  #     site_transfer/        <- transfer between the sites
  #     learning_curve/       <- learning curves of ridge regression (step 08)
  #     logs/                 <- run logs with timestamps

  paths = list(
    project_root    = PROJECT_ROOT,

    # ---- Input data --------------------------------------------------------
    data_raw          = file.path(PROJECT_ROOT, "data"),
    data_orthomosaics = file.path(PROJECT_ROOT, "data", "orthomosaics"),
    data_metadata     = file.path(PROJECT_ROOT, "data", "metadata"),
    data_extracted    = file.path(PROJECT_ROOT, "data", "extracted"),
    data_processed    = file.path(PROJECT_ROOT, "data", "processed"),

    # ---- Output directories ------------------------------------------------
    outputs           = file.path(PROJECT_ROOT, "outputs"),
    outputs_extraction = file.path(PROJECT_ROOT, "outputs", "extraction"),
    outputs_sampling_date    = file.path(PROJECT_ROOT, "outputs", "sampling_date"),
    outputs_growth_stage_windows    = file.path(PROJECT_ROOT, "outputs", "growth_stage_windows"),
    outputs_growth_stage_means    = file.path(PROJECT_ROOT, "outputs", "growth_stage_means"),
    outputs_site_transfer    = file.path(PROJECT_ROOT, "outputs", "site_transfer"),
    outputs_single_date = file.path(PROJECT_ROOT, "outputs", "single_date"),
    outputs_logs      = file.path(PROJECT_ROOT, "outputs", "logs")
  ),

  # ===========================================================================
  # 3. DATA DEFINITIONS
  # ===========================================================================
  # Canonical names for datasets, locations, platforms, and experimental
  # variables.  These drive file-naming conventions, subsetting logic, and
  # loop iterators throughout the pipeline.

  data = list(

    # ---- Dataset identifiers -----------------------------------------------
    # Each dataset is the cross of one Location x one Platform.
    # SF = SoyFACE (40.05°N, 88.24°W)
    # EF = Energy Farm (40.06°N, 88.19°W)
    # UAV = DJI Mavic 3 Multispectral (4 bands: Green, Red, Red Edge, NIR)
    # SATELLITE = Pléiades Neo 6-band (Airbus)
    datasets = c("SF_UAV", "EF_UAV", "SF_SATELLITE", "EF_SATELLITE",
                 "SF_COMBINED", "EF_COMBINED"),

    # ---- Locations ---------------------------------------------------------
    locations = c("SF", "EF"),

    # ---- Platforms ---------------------------------------------------------
    platforms = c("UAV", "SATELLITE", "COMBINED"),

    # ---- Planting dates ----------------------------------------------------
    # Used to compute Days After Planting (DAP).
    # SF was planted 5 days later than EF in the 2024 growing season.
    planting_dates = list(
      SF = as.Date("2024-06-04"),
      EF = as.Date("2024-05-30")
    ),

    # ---- Statistics used as predictor suffixes ------------------------------
    # After extraction, each vegetation index is available with multiple
    # summary statistics appended (e.g., NDVI_Mean, NDVI_P90).  Only the
    # statistics listed here are used as predictor features.
    # Rationale: Mean and Median capture central tendency, SD the spread,
    # and P10/P25/P75/P90 the distributional tails, which may correlate with
    # within-plot variability or canopy heterogeneity (reference:
    # Maimaitijiang et al., 2020, Remote Sensing of Environment).
    statistics_used = c("Mean", "Median", "SD", "P10", "P25", "P75", "P90"),

    # ---- Growth stages -----------------------------------------------------
    # Soybean phenological stages grouped by DAP.  Stage boundaries are based
    # on biweekly visual staging following Fehr et al. (1971) developmental
    # scale, as described in Tamang et al. (2026).
    #
    # Vegetative:     0 -- 45 DAP
    # Reproductive:  46 -- 80 DAP
    # Maturity:      81+ DAP
    #
    # These are the boundaries of the harmonized tables in data/processed and
    # of every growth-stage model.
    # Note: boundaries are inclusive on both sides; a timepoint at DAP=45
    # falls in Vegetative, DAP=46 falls in Reproductive.
    growth_stages = list(
      Vegetative   = list(label = "Vegetative",   dap_min =  0, dap_max =  45),
      Reproductive = list(label = "Reproductive", dap_min = 46, dap_max =  80),
      Maturity     = list(label = "Maturity",     dap_min = 81, dap_max = Inf)
    ),

    # ---- Temporal alignment ---------------------------------------------------
    # Spectral acquisitions (UAV/satellite) and LAI measurements occur on
    # different dates.  We use nearest-neighbor DAP matching with a tolerance
    # window to align spectral data to the 10 LAI timepoints.
    #
    # spectral_to_lai_tolerance: max DAP difference for spectral → LAI match.
    #   If the closest spectral date is > this many DAP from a LAI date,
    #   that spectral observation gets no LAI timepoint match.
    # alignment_quality: Excellent ≤1 DAP, Good ≤3, Fair ≤tolerance.
    temporal_alignment = list(
      spectral_to_lai_tolerance = 5L,
      alignment_quality = list(
        excellent_max = 1L,
        good_max      = 3L
      )
    ),

    # ---- Target (response) variables ---------------------------------------
    # yield:    final harvested yield (bu ac-1 at 13% moisture)
    # peak_lai: maximum of a local regression (loess) fitted to the 10 LAI
    #           readings of each plot
    #           (SunScan Canopy Analyzer, Delta-T Devices)
    # LAI_TP01 .. LAI_TP10: LAI measured at each of 10 timepoints
    target_variables = c(
      "yield", "peak_lai",
      paste0("LAI_TP", sprintf("%02d", 1:10))
    ),

    # ---- Check / control lines ----------------------------------------------
    # In the Type II Modified Augmented Design (Lin & Poushinsky, 1985),
    # three parental lines serve as replicated checks across blocks:
    #   LD11  = LD11-2170 (broad-leaf recurrent parent) — 25 plots (14 SF, 11 EF)
    #   713A  = PI 612713A (narrow-leaf donor parent 1) — 20 plots (10 SF, 10 EF)
    #   745   = PI 547745 (narrow-leaf donor parent 2)  — 20 plots (10 SF, 10 EF)
    #
    # LD11 is the RECURRENT parent: at BC3, each NIL is 93.75% LD11 background,
    # so LD11 is genetically representative of the population and is RETAINED.
    # The two PI donor parents (713A, 745) contribute only 6.25% of the genome
    # and are genetically distant from the NIL population — they are EXCLUDED.
    #
    # Set exclude_checks = FALSE to include all checks (sensitivity analysis).
    check_ids       = c("713A", "745"),      # donor parents to exclude
    retain_ids      = c("LD11"),             # recurrent parent to keep
    exclude_checks  = TRUE,

    # ---- Metadata columns --------------------------------------------------
    # Columns that are identifiers, grouping factors, or targets -- not
    # predictors.  Used to separate X (features) from Y and metadata during
    # preprocessing.
    metadata_cols = c(
      # Plot and genotype identifiers
      "Plot_ID",        # globally unique: paste(Location, Ortho_ID) — created in 01a
      "Ortho_ID",       # orthomosaic plot ID (matches spectral plot_id)
      "BC3_ID",         # genotype identifier (near-isogenic BC3F2:4 lines and checks)
      "Loc_ID",         # location-specific plot ID
      "Location", "Platform", "Line", "Leaf_type", "Spacing",
      # Harmonization operational columns
      "Timepoint", "Growth_Stage", "DAP", "Acquisition_Date",
      "LAI_TP_Matched", "LAI_DAP", "DAP_Difference", "Alignment_Quality",
      "Is_Check", "ProcessedFile",
      # Extraction-level metadata (carried through from extracted CSVs)
      "Field", "Date", "Source_TIF",
      # Target variables (not features)
      "yield", "peak_lai",
      paste0("LAI_TP", sprintf("%02d", 1:10)),
      # Combined-platform metadata (created by 01f_create_combined.R)
      # Timepoint is per-platform (UAV TP01 != Satellite TP01 in acquisition date)
      "UAV_DAP", "SAT_DAP", "Cross_Platform_DAP_Diff",
      "UAV_Acquisition_Date", "SAT_Acquisition_Date",
      "UAV_DAP_Difference", "SAT_DAP_Difference",
      "UAV_Alignment_Quality", "SAT_Alignment_Quality",
      "UAV_Timepoint", "SAT_Timepoint",
      "UAV_LAI_DAP", "SAT_LAI_DAP",
      "UAV_Date", "SAT_Date",
      "UAV_Source_TIF", "SAT_Source_TIF",
      "UAV_ProcessedFile", "SAT_ProcessedFile",
      "UAV_Field", "SAT_Field"
    )
  ),

  # ===========================================================================
  # 4. EXTRACTION PARAMETERS
  # ===========================================================================
  # Controls how spectral data are summarized from pixel populations within
  # each plot polygon.  The extraction scripts read these settings from
  # 00_image_processing/00_config_extraction.R (EXTRACTION_CONFIG, same
  # values); step 01 reads the statistics list below.

  extraction = list(

    # ---- Outlier detection -------------------------------------------------
    # Method: "unified_mask" applies a single boolean mask across all bands
    # simultaneously rather than removing outliers band-by-band.  This
    # preserves multivariate consistency -- a pixel is either kept or dropped
    # for all bands.
    #
    # Reference: Colomina & Molina (2014), ISPRS J Photogrammetry & RS.
    outlier_method    = "unified_mask",

    # Threshold in standard deviations.  Within each plot, a pixel is masked
    # when its z-score exceeds this value in any band.
    outlier_threshold = 3.0,

    # Minimum number of pixels a plot must contain before outlier removal is
    # applied.  With fewer than 30 pixels the SD is too noisy and the mask
    # risks removing valid data.
    # Plots with fewer than this many pixels skip outlier removal but still
    # compute summary statistics.
    min_pixels_for_outlier = 30L,

    # Optional buffer (in meters) to erode polygon edges before extraction,
    # reducing mixed-pixel contamination at plot boundaries.
    # NULL = no buffering (the default); set to e.g. 0.05 for a 5 cm inward
    # buffer if edge effects are detected.
    edge_buffer_m = NULL,

    # ---- Summary statistics to compute per plot ----------------------------
    # A set covering central tendency (Mean, Median), spread
    # (SD, CV, Range, IQR), shape (Skewness, Kurtosis), and quantiles
    # (P10, P25, P75, P90).  PixelCount and Pixels_Removed_Pct provide QC.
    #
    # Downstream modeling steps select a subset (see data$statistics_used).
    statistics = c(
      "Mean", "Median",
      "SD", "CV",
      "Min", "Max", "Range",
      "Skewness", "Kurtosis",
      "P10", "P25", "P75", "P90",
      "IQR",
      "PixelCount", "Pixels_Removed_Pct"
    ),

    # Kurtosis convention.  "excess" means the normal distribution has
    # kurtosis = 0 (Fischer definition).  Computed with e1071::kurtosis()
    # using type = 2, which matches SAS and SPSS defaults.
    # Reference: Joanes & Gill (1998), The Statistician, 47(1), 183-189.
    kurtosis_type = "excess",
    kurtosis_e1071_type = 2L
  ),

  # ===========================================================================
  # 5. PREPROCESSING PARAMETERS
  # ===========================================================================
  # Applied after extraction and before model training to remove degenerate
  # features, handle missing data, and ensure a clean predictor matrix.

  preprocessing = list(

    # ---- Near-zero variance filter -----------------------------------------
    # Removes features with very low variability that contribute noise.
    # freq_cut: ratio of the most-common value to the second-most-common;
    #           95/5 = 19:1 means if the top value is 19x more frequent, flag.
    # unique_cut: percent of unique values; if < 10% of samples are unique,
    #             flag.  Together these replicate caret::nearZeroVar defaults.
    # Reference: Kuhn & Johnson (2013), Applied Predictive Modeling, Ch. 3.
    nzv_freq_cut   = 95 / 5,
    nzv_unique_cut = 10,

    # ---- Missing data ------------------------------------------------------
    # Features with more than 50% missing values are dropped entirely.
    # Remaining NAs are imputed column-wise with the median, which is robust
    # to skew and outliers.
    # Reference: Little & Rubin (2002), Statistical Analysis with Missing
    #            Data, 2nd ed.
    missing_threshold   = 0.50,
    imputation_method   = "median",

    # ---- Train-only variance filtering -------------------------------------
    # If TRUE, near-zero variance detection uses only the training fold,
    # preventing information leakage from validation/test sets.
    # Reference: Hastie, Tibshirani & Friedman (2009), ESL, Section 7.10.2.
    variance_on_train_only = TRUE
  ),

  # ===========================================================================
  # 6. DATA SPLITTING
  # ===========================================================================
  # Controls how the data are partitioned for train / validation / test and
  # how many replications are used to quantify sampling variability.

  splitting = list(

    # Proportions must sum to 1.0.
    train_prop = 0.70,
    val_prop   = 0.15,
    test_prop  = 0.15,

    # Number of independent random train/val/test splits.  50 reps gives a
    # good balance between computational cost and stable estimates of
    # prediction-error distributions.
    # Reference: Molinaro et al. (2005), Bioinformatics, 21(15), 3301-3307.
    n_reps = 50L,

    # ---- Stratified splitting ----------------------------------------------
    # The continuous target is discretized into n_strata_bins equal-frequency
    # bins (quantile-based) to ensure each split preserves the target
    # distribution.  min_per_stratum prevents strata with too few observations
    # from causing sampling failures.
    n_strata_bins   = 5L,
    min_per_stratum = 3L,

    # adaptive_binning: if TRUE and any stratum has fewer than
    # min_per_stratum observations, adjacent bins are merged until the
    # minimum is satisfied.  Prevents errors in small or skewed datasets.
    adaptive_binning = TRUE
  ),

  # ===========================================================================
  # 6b. HYPERPARAMETER TUNING
  # ===========================================================================
  # Controls how hyperparameters are selected.
  # Default (cv_folds = NULL): use held-out validation set (70/15/15 split).
  # Set cv_folds to an integer >= 2 to use K-fold CV within the training set
  # instead.  When active, val_prop should be set to 0 (85/0/15 split) so
  # all non-test data is used for training + CV.

  tuning = list(
    cv_folds = NULL   # NULL = validation-set tuning. Set to 5L for 5-fold CV.
  ),

  # ===========================================================================
  # 7. FEATURE SCALING
  # ===========================================================================
  # Only models that rely on distance metrics or regularization penalties
  # require scaled features.  Tree-based models (RF, XGBoost) are invariant.

  scaling = list(

    # Models whose feature matrices are z-score standardized before fitting.
    models_needing_scaling = c("lasso", "ridge", "svm", "pls"),

    # "z-score": subtract mean, divide by SD.
    # Alternatives could include "min-max" or "robust" (median/IQR).
    method = "z-score",

    # How to handle features with zero variance (SD = 0) during scaling:
    # "set_to_one" replaces SD with 1 so the feature becomes mean-centered
    # but not inflated.  This avoids division-by-zero NaN/Inf.
    handle_zero_variance = "set_to_one"
  ),

  # ===========================================================================
  # 8. MODEL CONFIGURATIONS
  # ===========================================================================
  # Each entry defines the hyper-parameter search grid or fixed settings for
  # one learner.  The pipeline iterates over CONFIG$models to train each.
  #
  # General references:
  #   - Hastie, Tibshirani & Friedman (2009), Elements of Statistical Learning
  #   - James et al. (2013), Introduction to Statistical Learning
  #   - Kuhn & Johnson (2013), Applied Predictive Modeling


  models = list(

    # Which models to train.  NULL = all 7 (lasso, ridge, lm, pls, rf, xgboost, svm).
    # Set explicitly to run a subset, e.g. drop underperformers on small data.
    # Steps 02 and 03 ran with all seven models (model_names = NULL); the later
    # steps use these four.
    model_names = c("lasso", "ridge", "rf", "svm"),

    # ---- LASSO (L1-penalized regression) -----------------------------------
    # alpha = 1 gives pure L1 penalty (glmnet convention).
    # lambda_seq spans a wide range on the log scale; glmnet internally
    # selects the best via cross-validation.
    # Reference: Tibshirani (1996), JRSS-B, 58(1), 267-288.
    lasso = list(
      alpha      = 1,
      lambda_seq = 10^seq(-4, 1, length.out = 100)
    ),

    # ---- RIDGE (L2-penalized regression) -----------------------------------
    # alpha = 0 gives pure L2 penalty.  Wider upper range than LASSO because
    # L2 shrinkage is gentler and larger lambdas may be optimal.
    # Reference: Hoerl & Kennard (1970), Technometrics, 12(1), 55-67.
    ridge = list(
      alpha      = 0,
      lambda_seq = 10^seq(-4, 2, length.out = 100)
    ),

    # ---- Stepwise Linear Model (forward selection by correlation) ----------
    # A simple wrapper that fits OLS on the top-k features ranked by
    # absolute correlation with the target, sweeping over k.
    # n_features_seq is built at runtime because p (number of predictors)
    # varies by dataset.  vif_threshold checks for multicollinearity;
    # features with VIF > 10 are iteratively dropped.
    # Reference: Kutner et al. (2004), Applied Linear Statistical Models.
    lm = list(
      n_features_seq = NULL,   # set at runtime: seq(5, min(50, p), by = 5)
      n_features_by  = 5L,
      n_features_min = 5L,
      n_features_max = 50L,
      vif_threshold  = 10
    ),

    # ---- Partial Least Squares (PLS) ---------------------------------------
    # max_ncomp is the upper limit on latent components.  The optimal number
    # is chosen via cross-validation within the training fold.
    # Reference: Wold et al. (2001), Chemometrics & Intelligent Lab Systems.
    pls = list(
      max_ncomp = 20L
    ),

    # ---- Random Forest (RF) ------------------------------------------------
    # mtry_multipliers scale the regression default p/3 (Breiman 2001;
    # Liaw & Wiener 2002).  Note: sqrt(p) is the classification default;
    # p/3 is correct for regression.  ntree fixed at 500 because OOB error
    # converges monotonically with more trees — additional trees add only
    # compute cost.  nodesize controls tree depth / regularization.
    # Reference: Breiman (2001), Machine Learning, 45(1), 5-32.
    rf = list(
      mtry_multipliers = c(0.5, 1, 1.5, 2),
      ntree_seq        = 500L,
      nodesize_seq     = c(5L, 10L, 15L)
    ),

    # ---- XGBoost (Gradient-Boosted Trees) ----------------------------------
    # A grid over the most influential hyperparameters.  Early stopping after
    # 20 rounds without improvement, with at most 500 rounds, limits
    # overfitting on small data sets (about 30-200 plots).
    # Reference: Chen & Guestrin (2016), KDD, 785-794.
    xgboost = list(
      max_depth_seq        = c(3L, 4L, 5L, 6L, 8L),
      eta_seq              = c(0.01, 0.05, 0.1, 0.2),
      subsample_seq        = c(0.6, 0.8, 1.0),
      colsample_bytree_seq = c(0.6, 0.8, 1.0),
      nrounds_max          = 500L,
      early_stop           = 20L
    ),

    # ---- Support Vector Machine (SVM) --------------------------------------
    # Radial-basis-function kernel with a 2D grid over cost C and kernel
    # width gamma, both on log-10 scales.  gamma capped at 10^0 = 1.0
    # because higher values produce extreme overfitting with z-scored
    # features — each support vector only influences its immediate
    # neighborhood, collapsing to a nearest-neighbor lookup.
    # Reference: Vapnik (1995), The Nature of Statistical Learning Theory.
    svm = list(
      C_seq     = 10^seq(-2, 3, length.out = 7),
      gamma_seq = 10^seq(-4, 0, length.out = 6),
      kernel    = "radial"
    )
  ),

  # ===========================================================================
  # 9. VARIABLE IMPORTANCE
  # ===========================================================================
  # Settings for computing feature-importance scores.  Most models have
  # built-in importance (RF: %IncMSE, LASSO/Ridge: |coefficients|, XGBoost:
  # gain); SVM lacks a native method, so we use permutation importance.

  importance = list(

    # For SVM: permutation importance shuffles each feature and measures the
    # increase in prediction error.  This is model-agnostic and reliable.
    # Reference: Breiman (2001), Machine Learning, 45(1), 5-32 (first
    # proposal); Fisher et al. (2019), JMLR, 20(1), 1-11.
    svm_method     = "permutation",

    # Number of permutation rounds per feature.  50 is a practical trade-off:
    # enough to produce stable importance rankings without excessive runtime.
    n_permutations = 50L,

    # Importance scores are divided by the largest score within each model
    # and replication (range 0-1), so they can be compared across models.
    normalize      = TRUE
  ),

  # ===========================================================================
  # 10. META-MODELING / STACKING (GROWTH-STAGE MEAN AND WHOLE-SEASON MODELS)
  # ===========================================================================
  # Combines predictions from the base learners into an ensemble via
  # out-of-fold (OOF) stacking.

  meta_modeling = list(

    # "oof_stacking": each base learner generates out-of-fold predictions on
    # the training data using 5-fold CV.  These OOF predictions become the
    # features for the meta-learner, avoiding information leakage.
    # Reference: Wolpert (1992), Neural Networks, 5(2), 241-259 (stacked
    # generalization); van der Laan et al. (2007), Statistical Applications
    # in Genetics and Molecular Biology, 6(1) (super learner).
    method        = "oof_stacking",
    n_folds_oof   = 5L,

    # Meta-learner for stacking.  Ridge (L2-regularized) is the classic
    # stacking combiner (Breiman 1996; Ting & Witten 1999).
    # With only 4 base model inputs, complex meta-learners risk overfitting.
    meta_learners = c("ridge"),

    # How to handle errors in individual base-learner folds:
    # "log_and_skip" records the failure in the log and continues with the
    # remaining base learners, rather than aborting the entire stack.
    error_handling = "log_and_skip"
  ),

  # ===========================================================================
  # 11. SITE TRANSFER
  # ===========================================================================
  # How well a model trained at one site predicts the other site, and whether
  # adding increasing proportions of the other site's plots (cross-site data
  # pooling) improves the predictions.

  transfer = list(

    # ---- Models of the site-transfer experiments ---------------------------
    # Four models: LASSO (sparse/feature selection), Ridge (dense
    # regularization), RF (nonlinear ensemble), SVM (kernel).
    # RF dominates compute time; lasso/ridge/svm add minimal overhead.
    model_names = c("lasso", "ridge", "rf", "svm"),

    # ---- R-squared calculation method --------------------------------------
    # "ss_based": R2 = 1 - SS_res / SS_tot, which can be negative when the
    # model is worse than predicting the mean.  This is the standard
    # definition for cross-domain evaluation (not the squared correlation).
    # Reference: Kvalseth (1985), The American Statistician, 39(4), 279-285.
    r2_method = "ss_based",

    # ---- Experiment labels -------------------------------------------------
    adaptation_label     = "cross_site_pooling",

    # ---- Target-domain proportions for cross-site data pooling --------------
    # 0.0  = pure direct transfer (zero target data)
    # 0.1--0.5 = fine 10% increments in the steep part of the learning curve
    # 0.75 = near-ceiling check before full target-domain
    # 1.0  = full target-domain training set (upper bound baseline)
    target_proportions = c(0.0, 0.1, 0.2, 0.3, 0.4, 0.5, 0.75, 1.0),

    # ---- Direct transfer repetitions ---------------------------------------
    # Run N reps with different train/val splits on source data to capture
    # uncertainty from hyperparameter selection. Each rep uses a different
    # seed for the 85/15 train/val split, yielding different HP choices.
    # 50 repetitions, as in the other modeling steps.
    n_reps_direct_transfer = 50L,

    # ---- Cross-site pooling repetitions ------------------------------------
    # Repetitions of the cross-site pooling and target-only experiments at
    # each proportion: 50, as in the other modeling steps.
    n_reps_pooling = 50L
  ),

  # ===========================================================================
  # 11b. LEARNING CURVE ANALYSIS (SAMPLE SIZE DIAGNOSTIC)
  # ===========================================================================
  # Trains models on increasing fractions of the training data to assess
  # whether performance has plateaued at the available sample size.
  # Used by step 08 (08_learning_curve/) on the whole-season features.
  #
  # Reference: Figueroa et al. (2012), BMC Medical Informatics, 12, 8.

  learning_curve = list(

    # Training-set fractions to evaluate (of the 70% training portion).
    # 1.0 = the full training set.
    # Finer grid for smoother learning curves and more precise plateau detection.
    train_fractions = c(0.25, 0.35, 0.45, 0.55, 0.65, 0.75, 0.85, 0.95, 1.0),

    # Number of independent repetitions per fraction (run_learning_curve.R
    # sets the same number itself, N_REPS = 50).  The repetitions use
    # CONFIG$reproducibility$rep_seed_fn, like the model steps.
    n_reps = 50L,

    # Not read by step 08, which fits ridge regression only
    # (08_learning_curve/ridge/run_learning_curve.R).
    models = c("lasso", "ridge", "lm", "pls", "rf", "xgboost", "svm"),

    # Plateau detection: if the absolute change in median R² between the
    # 0.75 and 1.0 fractions is less than this threshold, the learning curve
    # is considered to have plateaued.
    plateau_threshold = 0.02
  ),

  # ===========================================================================
  # 12. REPRODUCIBILITY
  # ===========================================================================
  # All randomness in the pipeline flows from master_seed or rep_seed_fn,
  # ensuring every result can be exactly reproduced.

  reproducibility = list(

    # Global seed used for any one-off random operations.
    master_seed = 42L,

    # Per-replication seed function.  Each replication r gets its own
    # deterministic seed = r * 1000 + 42.  This ensures that adding
    # replications does not change the seeds of earlier ones.
    rep_seed_fn = function(rep) rep * 1000L + 42L,

    # Session information (R version, platform, package versions) is written
    # to outputs/logs/session_info.txt by init_session().
    log_session = TRUE,

    # If TRUE, intermediate results are saved as .rds files so runs can be
    # resumed after interruption (checkpointing).
    save_rds = TRUE,

    # Save a checkpoint every N replications to guard against crashes.
    checkpoint_interval = 5L
  ),

  # ===========================================================================
  # 13. PARALLEL PROCESSING
  # ===========================================================================
  # Not read by the current steps: steps 05 to 07 run their repetitions with
  # parallel::mclapply() on the CPUs that SLURM allocates
  # (SLURM_CPUS_PER_TASK); the other steps run sequentially.

  parallel = list(

    # Maximum number of cores.
    max_cores = 16L,

    # "auto": on Linux/macOS selects FORK (faster, shared memory); on
    # Windows falls back to PSOCK (separate R processes).
    # Override to "FORK" or "PSOCK" to force a specific back-end.
    cluster_type = "auto",

    # PSOCK clusters occasionally fail to initialize due to port collisions
    # or firewall rules.  Retry up to this many times before aborting.
    psock_max_retries = 5L,

    # Global timeout (seconds) for any single parallel task.  7200 s = 2 h.
    timeout_seconds = 7200L
  ),

  # ===========================================================================
  # 14. CONFIDENCE INTERVALS
  # ===========================================================================
  # Settings for the intervals reported in the results tables: percentile
  # intervals of each metric across the repetitions (repeated random
  # splits), not bootstrap intervals; see aggregate_metrics_across_reps()
  # in R/utils_metrics.R.

  ci = list(

    # Nominal confidence level.  0.95 = 95% CI (the field-standard default).
    confidence_level = 0.95,

    # "percentile": the 2.5th and 97.5th percentiles of the metric across
    # the repetitions (for confidence_level = 0.95).
    method = "percentile"
  )

)


###############################################################################
# VALIDATION HELPER                                                           #
###############################################################################
# Quick sanity checks run when this file is sourced.  Catches typos early.

local({
  # Check split proportions sum to 1
  split_sum <- CONFIG$splitting$train_prop +
               CONFIG$splitting$val_prop   +
               CONFIG$splitting$test_prop
  if (abs(split_sum - 1.0) > 1e-10) {
    stop("[CONFIG] train_prop + val_prop + test_prop = ", split_sum,
         ", but must equal 1.0", call. = FALSE)
  }

  # Check confidence level is in (0, 1)
  cl <- CONFIG$ci$confidence_level
  if (cl <= 0 || cl >= 1) {
    stop("[CONFIG] confidence_level must be in (0, 1), got: ", cl,
         call. = FALSE)
  }

  # Ensure all model names are lower-case for consistency
  model_names <- names(CONFIG$models)
  if (!all(model_names == tolower(model_names))) {
    warning("[CONFIG] Model names should be lower-case: ",
            paste(model_names[model_names != tolower(model_names)],
                  collapse = ", "),
            call. = FALSE)
  }

  # Report successful load
  message("[CONFIG] Loaded pipeline configuration | project root: ", CONFIG$paths$project_root)
})
