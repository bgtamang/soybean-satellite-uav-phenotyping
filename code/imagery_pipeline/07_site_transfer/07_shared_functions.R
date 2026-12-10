###############################################################################
#                                                                             #
#   07_shared_functions.R                                                     #
#   Site transfer: transfer of models between the sites                       #
#                                                                             #
#   Shared functions of the site-transfer models.  Every experiment of this   #
#   step calls one or more of these functions, so the method is the same      #
#   across the scripts of this step.                                          #
#                                                                             #
#   Functions                                                                 #
#   ---------                                                                 #
#     direct_transfer()         -- train on ALL source, test on ALL target    #
#     cross_site_pooling()     -- source + proportion of target               #
#     target_only_training()    -- target proportion only                     #
#     find_common_features()    -- intersection of feature columns            #
#                                                                             #
#   Methodological notes                                                      #
#   --------------------                                                      #
#     - R2 = 1 - SS_res / SS_tot on TARGET test data                          #
#     - Cross-site data pooling retrains on source + target plots (no         #
#       fine-tuning of a trained model)                                       #
#     - Preprocessing is ALWAYS train-only                                    #
#     - Plot-aware splitting                                                  #
#     - Errors are logged, never silently swallowed                           #
#                                                                             #
#   Dependencies (sourced by caller):                                         #
#     config/config.R, R/utils_common.R, R/utils_data.R,                      #
#     R/utils_preprocessing.R, R/utils_splitting.R, R/utils_models.R,         #
#     R/utils_metrics.R                                                       #
#                                                                             #
#   Author:  Bishal G. Tamang                                                 #
###############################################################################


# =============================================================================
# HELPER: Find common features between two datasets
# =============================================================================

#' Find the intersection of feature columns between two data.frames
#'
#' Cross-location transfer requires features that exist in BOTH source and
#' target datasets.  UAV and Satellite datasets may have different bands or
#' vegetation indices depending on sensor capabilities and data availability.
#'
#' @param source_data  data.frame from the source domain.
#' @param target_data  data.frame from the target domain.
#' @param config       Pipeline configuration list (used to identify metadata cols).
#' @return Character vector of feature column names common to both datasets.
find_common_features <- function(source_data, target_data, config) {

  if (!is.data.frame(source_data) || !is.data.frame(target_data)) {
    stop("find_common_features: both inputs must be data.frames.", call. = FALSE)
  }

  source_feats <- identify_feature_cols(source_data, config)
  target_feats <- identify_feature_cols(target_data, config)

  common <- intersect(source_feats, target_feats)

  if (length(common) == 0) {
    log_msg("WARNING: No common features between source and target datasets.",
            level = "WARN")
  } else {
    log_msg(paste0("Found ", length(common), " common features (",
                    length(source_feats), " source, ",
                    length(target_feats), " target)."))
  }

  common
}


# =============================================================================
# DIRECT TRANSFER
# =============================================================================

#' Direct transfer: train on ALL source data, test on ALL target data
#'
#' This is the simplest cross-domain evaluation.  The model is trained
#' entirely on one domain (source) and evaluated on another (target).
#'
#' R-squared is computed as 1 - SS_res / SS_tot on the TARGET
#' domain test data, NOT as cor(obs, pred)^2.  The SS-based definition
#' can be negative when the model predicts worse than the target mean,
#' which shows when a transfer fails.
#'
#' Preprocessing (imputation, NZV removal, scaling) learns
#' parameters from the SOURCE training set ONLY and applies them to
#' TARGET test data.  This prevents data leakage.
#'
#' @param source_data   data.frame -- full source-domain data (used for training).
#' @param target_data   data.frame -- full target-domain data (used for testing).
#' @param feature_cols  Character vector -- feature columns (common between domains).
#' @param target_col    Character string -- name of the response variable.
#' @param config        Pipeline configuration list.
#' @param seed          Integer seed for train/val split (enables multiple reps
#'                      with different hyperparameter selections).
#' @param log_file      Optional path to log file.
#' @return A named list with one element per model.  Each element is a list
#'   containing: model_name, test_metrics (from calc_all_metrics), predictions,
#'   observed.
direct_transfer <- function(source_data, target_data, feature_cols, target_col,
                            config, seed = NULL, log_file = NULL) {

  log_msg(paste0("Direct transfer: training on source (n=", nrow(source_data),
                  "), testing on target (n=", nrow(target_data), ")"),
          log_file = log_file)

  # --- Validate inputs -------------------------------------------------------
  validate_data_structure(source_data, c(feature_cols, target_col), "source_data")
  validate_data_structure(target_data, c(feature_cols, target_col), "target_data")

  # --- Remove rows with NA in target variable ---------------------------------
  source_na <- is.na(source_data[[target_col]])
  target_na <- is.na(target_data[[target_col]])
  if (any(source_na)) {
    log_msg(paste0("  Removing ", sum(source_na), " source rows with NA in '",
                    target_col, "'"), log_file = log_file)
    source_data <- source_data[!source_na, , drop = FALSE]
  }
  if (any(target_na)) {
    log_msg(paste0("  Removing ", sum(target_na), " target rows with NA in '",
                    target_col, "'"), log_file = log_file)
    target_data <- target_data[!target_na, , drop = FALSE]
  }

  # --- Extract X and y -------------------------------------------------------
  X_source <- as.matrix(source_data[, feature_cols, drop = FALSE])
  y_source <- source_data[[target_col]]

  X_target <- as.matrix(target_data[, feature_cols, drop = FALSE])
  y_target <- target_data[[target_col]]

  # --- For direct transfer we need a validation set for hyperparameter tuning.
  #     Split source into source_train and source_val (plot-aware).
  #     All of target is used as the test set.
  #     Use 85/15 train/val with NO inner test set -- the real test set is
  #     the entire target domain.
  if (is.null(seed)) {
    seed <- config$reproducibility$master_seed %||% 42L
  }
  set.seed(seed)

  inner_config <- config
  inner_config$splitting$train_prop <- 0.85
  inner_config$splitting$val_prop   <- 0.15
  inner_config$splitting$test_prop  <- 0.0

  source_split <- safe_tryCatch(
    create_plot_aware_split(source_data, target_col, inner_config, seed = seed),
    context = "direct_transfer: splitting source data",
    log_file = log_file
  )

  if (is.null(source_split)) {
    log_msg("direct_transfer: failed to split source data. Aborting.",
            level = "ERROR", log_file = log_file)
    return(NULL)
  }

  X_train <- as.matrix(source_split$train[, feature_cols, drop = FALSE])
  y_train <- source_split$train[[target_col]]
  X_val   <- as.matrix(source_split$val[, feature_cols, drop = FALSE])
  y_val   <- source_split$val[[target_col]]

  # --- Preprocess: train-only ---------------------------------
  pp <- preprocess_pipeline(X_train, X_val, X_target, config,
                            needs_scaling = FALSE)
  X_train_pp <- pp$X_train
  X_val_pp   <- pp$X_val
  X_test_pp  <- pp$X_test

  # Update feature names after NZV removal
  feature_names_pp <- colnames(X_train_pp)
  if (is.null(feature_names_pp)) {
    feature_names_pp <- paste0("V", seq_len(ncol(X_train_pp)))
  }

  # --- Dynamically set lm n_features_seq based on available features ----------
  p <- ncol(X_train_pp)
  config$models$lm$n_features_seq <- seq(
    config$models$lm$n_features_min %||% 5L,
    min(config$models$lm$n_features_max %||% 50L, p),
    by = config$models$lm$n_features_by %||% 5L
  )
  if (length(config$models$lm$n_features_seq) == 0) {
    config$models$lm$n_features_seq <- min(p, 5L)
  }

  # --- Train the models and evaluate on target test -------------------------
  all_results <- train_all_models(
    X_train       = X_train_pp,
    y_train       = y_train,
    X_val         = X_val_pp,
    y_val         = y_val,
    X_test        = X_test_pp,
    y_test        = y_target,
    feature_names = feature_names_pp,
    config        = config,
    log_file      = log_file
  )

  # --- Package results --------------------------------------------------------
  results <- list()
  model_names <- config$models$model_names %||%
    c("lasso", "ridge", "lm", "pls", "rf", "xgboost", "svm")

  for (m in model_names) {
    if (!is.null(all_results[[m]])) {
      results[[m]] <- list(
        model_name    = m,
        test_metrics  = all_results[[m]]$test_metrics,
        predictions   = all_results[[m]]$test_preds,
        observed      = y_target,
        test_plot_ids = target_data[["Plot_ID"]]
      )
    } else {
      log_msg(paste0("direct_transfer: model ", toupper(m), " failed."),
              level = "WARN", log_file = log_file)
    }
  }

  log_msg("Direct transfer complete.", log_file = log_file)
  results
}


# =============================================================================
# CROSS-SITE DATA POOLING
# =============================================================================

#' Cross-site data pooling: source + proportion of target -> train, rest of target -> test
#'
#' This is CROSS-SITE DATA POOLING, not "fine-tuning".  We do not
#' start from a pre-trained source model and adjust weights -- instead we
#' retrain from scratch on the union of all source data and a proportion
#' of target data.
#'
#' Preprocessing learns parameters from the COMBINED
#' training set (source + target_train) and applies them to target_test.
#'
#' The target proportion split is plot-aware -- entire plots go
#' to either target_train or target_test, never split across.
#'
#' @param source_data   data.frame -- full source-domain data.
#' @param target_data   data.frame -- full target-domain data.
#' @param feature_cols  Character vector of common feature columns.
#' @param target_col    Character string -- name of the response variable.
#' @param proportion    Numeric in (0, 1) -- fraction of target plots for training.
#' @param config        Pipeline configuration list.
#' @param seed          Integer seed for reproducibility.
#' @param log_file      Optional path to log file.
#' @return A named list with one element per model, each containing:
#'   model_name, test_metrics, proportion, n_target_train, n_target_test,
#'   n_source.
cross_site_pooling <- function(source_data, target_data, feature_cols,
                                target_col, proportion, config,
                                seed = 42L, log_file = NULL) {

  log_msg(paste0("Cross-site data pooling: proportion=", proportion,
                  ", source n=", nrow(source_data),
                  ", target n=", nrow(target_data)),
          log_file = log_file)

  # --- Validate inputs -------------------------------------------------------
  stopifnot(is.numeric(proportion), length(proportion) == 1,
            proportion > 0, proportion < 1)

  validate_data_structure(source_data, c(feature_cols, target_col), "source_data")
  validate_data_structure(target_data, c(feature_cols, target_col), "target_data")

  # --- Remove rows with NA in target variable ---------------------------------
  source_na <- is.na(source_data[[target_col]])
  target_na <- is.na(target_data[[target_col]])
  if (any(source_na)) {
    log_msg(paste0("  Removing ", sum(source_na), " source rows with NA in '",
                    target_col, "'"), log_file = log_file)
    source_data <- source_data[!source_na, , drop = FALSE]
  }
  if (any(target_na)) {
    log_msg(paste0("  Removing ", sum(target_na), " target rows with NA in '",
                    target_col, "'"), log_file = log_file)
    target_data <- target_data[!target_na, , drop = FALSE]
  }

  # --- Plot-aware split of target into train / test -----------------
  # Use a temporary config with the desired proportion for the train split.
  # val_prop is set to 0 because we do not tune on target validation data;
  # tuning uses a subset of the combined training data.
  split_config <- config
  split_config$splitting$train_prop <- proportion
  split_config$splitting$val_prop   <- 0.0
  split_config$splitting$test_prop  <- 1.0 - proportion

  set.seed(seed)

  target_split <- safe_tryCatch(
    create_plot_aware_split(target_data, target_col, split_config, seed = seed),
    context = paste0("cross_site_pooling: splitting target at proportion=", proportion),
    log_file = log_file
  )

  if (is.null(target_split)) {
    log_msg("cross_site_pooling: target split failed. Aborting.",
            level = "ERROR", log_file = log_file)
    return(NULL)
  }

  target_train <- target_split$train
  target_test  <- target_split$test

  # If val split captured any plots, merge them into test to preserve all data.
  if (nrow(target_split$val) > 0) {
    target_test <- rbind(target_test, target_split$val)
  }

  log_msg(paste0("  Target split: train=", nrow(target_train),
                  " rows (", length(target_split$train_plots), " plots), test=",
                  nrow(target_test), " rows"),
          log_file = log_file)

  # --- Combine source + target_train for training -----------------------------
  # Only keep common feature columns + target column + Plot_ID for row tracking
  keep_cols <- c(feature_cols, target_col)
  # Also include metadata needed for validation splitting (BC3_ID for genotype-
  # level splitting; falls back to plot-level if not present in both datasets)
  meta_for_split <- intersect(c("Plot_ID", "BC3_ID", "Spacing", "Leaf_type"),
                               colnames(source_data))
  keep_all <- unique(c(keep_cols, meta_for_split))

  # Ensure both datasets have the needed columns
  combined_cols <- intersect(keep_all, intersect(colnames(source_data),
                                                  colnames(target_train)))
  combined_train <- rbind(source_data[, combined_cols, drop = FALSE],
                          target_train[, combined_cols, drop = FALSE])

  log_msg(paste0("  Combined training set: ", nrow(combined_train), " rows (",
                  nrow(source_data), " source + ", nrow(target_train), " target)"),
          log_file = log_file)

  # --- Split combined training set into train/val for hyperparameter tuning ---
  # Use 85/15 train/val with NO inner test set -- the real test set is
  # target_test, already held out above.  Using the default 70/15/15 would
  # silently discard 15% of the combined training data.
  val_seed <- seed + 9999L
  set.seed(val_seed)

  inner_config <- config
  inner_config$splitting$train_prop <- 0.85
  inner_config$splitting$val_prop   <- 0.15
  inner_config$splitting$test_prop  <- 0.0

  combined_split <- safe_tryCatch(
    create_plot_aware_split(combined_train, target_col, inner_config, seed = val_seed),
    context = "cross_site_pooling: splitting combined train into train/val",
    log_file = log_file
  )

  if (is.null(combined_split)) {
    log_msg("cross_site_pooling: combined train/val split failed. Aborting.",
            level = "ERROR", log_file = log_file)
    return(NULL)
  }

  X_train <- as.matrix(combined_split$train[, feature_cols, drop = FALSE])
  y_train <- combined_split$train[[target_col]]
  X_val   <- as.matrix(combined_split$val[, feature_cols, drop = FALSE])
  y_val   <- combined_split$val[[target_col]]
  X_test  <- as.matrix(target_test[, feature_cols, drop = FALSE])
  y_test  <- target_test[[target_col]]

  # --- Preprocess: train-only on combined training data -------
  pp <- preprocess_pipeline(X_train, X_val, X_test, config,
                            needs_scaling = FALSE)
  X_train_pp <- pp$X_train
  X_val_pp   <- pp$X_val
  X_test_pp  <- pp$X_test

  feature_names_pp <- colnames(X_train_pp)
  if (is.null(feature_names_pp)) {
    feature_names_pp <- paste0("V", seq_len(ncol(X_train_pp)))
  }

  # --- Set lm n_features_seq -------------------------------------------------
  p <- ncol(X_train_pp)
  config$models$lm$n_features_seq <- seq(
    config$models$lm$n_features_min %||% 5L,
    min(config$models$lm$n_features_max %||% 50L, p),
    by = config$models$lm$n_features_by %||% 5L
  )
  if (length(config$models$lm$n_features_seq) == 0) {
    config$models$lm$n_features_seq <- min(p, 5L)
  }

  # --- Train the models, evaluate on target_test ----------------------------
  all_results <- train_all_models(
    X_train       = X_train_pp,
    y_train       = y_train,
    X_val         = X_val_pp,
    y_val         = y_val,
    X_test        = X_test_pp,
    y_test        = y_test,
    feature_names = feature_names_pp,
    config        = config,
    log_file      = log_file
  )

  # --- Package results --------------------------------------------------------
  results <- list()
  model_names <- config$models$model_names %||%
    c("lasso", "ridge", "lm", "pls", "rf", "xgboost", "svm")
  test_plot_ids <- target_test[["Plot_ID"]]

  for (m in model_names) {
    if (!is.null(all_results[[m]])) {
      results[[m]] <- list(
        model_name     = m,
        test_metrics   = all_results[[m]]$test_metrics,
        predictions    = all_results[[m]]$test_preds,
        observed       = y_test,
        test_plot_ids  = test_plot_ids,
        proportion     = proportion,
        n_target_train = nrow(target_train),
        n_target_test  = nrow(target_test),
        n_source       = nrow(source_data),
        experiment     = "cross_site_pooling"
      )
    }
  }

  results
}


# =============================================================================
# TARGET-ONLY TRAINING (CONTROL)
# =============================================================================

#' Target-only training: train on proportion of target ONLY, test on remainder
#'
#' This is the control for cross-site pooling.  If cross_site_pooling
#' (source + target) does not outperform target_only at the same
#' proportion, then the source data provides no value -- transfer is
#' not beneficial.
#'
#' Uses the SAME target_train / target_test split as cross_site_pooling
#' so that both are tested on the same plots.  The only difference
#' is that source data is NOT included in training.
#'
#' @param target_data   data.frame -- full target-domain data.
#' @param feature_cols  Character vector of feature columns.
#' @param target_col    Character string -- name of the response variable.
#' @param proportion    Numeric in (0, 1) -- fraction of target plots for training.
#' @param config        Pipeline configuration list.
#' @param seed          Integer seed -- MUST match the seed used in
#'                      cross_site_pooling for the same proportion.
#' @param log_file      Optional path to log file.
#' @return Same structure as cross_site_pooling output but with
#'   experiment = "target_only".
target_only_training <- function(target_data, feature_cols, target_col,
                                 proportion, config,
                                 seed = 42L, log_file = NULL) {

  log_msg(paste0("Target-only training (control): proportion=", proportion,
                  ", target n=", nrow(target_data)),
          log_file = log_file)

  # --- Validate inputs -------------------------------------------------------
  stopifnot(is.numeric(proportion), length(proportion) == 1,
            proportion > 0, proportion < 1)

  validate_data_structure(target_data, c(feature_cols, target_col), "target_data")

  # --- Remove rows with NA in target variable ---------------------------------
  target_na <- is.na(target_data[[target_col]])
  if (any(target_na)) {
    log_msg(paste0("  Removing ", sum(target_na), " target rows with NA in '",
                    target_col, "'"), log_file = log_file)
    target_data <- target_data[!target_na, , drop = FALSE]
  }

  # --- Plot-aware split of target into train / test (same seed as cross_site_pooling) ---
  split_config <- config
  split_config$splitting$train_prop <- proportion
  split_config$splitting$val_prop   <- 0.0
  split_config$splitting$test_prop  <- 1.0 - proportion

  set.seed(seed)

  target_split <- safe_tryCatch(
    create_plot_aware_split(target_data, target_col, split_config, seed = seed),
    context = paste0("target_only_training: splitting target at proportion=", proportion),
    log_file = log_file
  )

  if (is.null(target_split)) {
    log_msg("target_only_training: target split failed. Aborting.",
            level = "ERROR", log_file = log_file)
    return(NULL)
  }

  target_train <- target_split$train
  target_test  <- target_split$test

  # If val split captured any plots, merge them into test to preserve all data.
  if (nrow(target_split$val) > 0) {
    target_test <- rbind(target_test, target_split$val)
  }

  log_msg(paste0("  Target-only split: train=", nrow(target_train),
                  " rows, test=", nrow(target_test), " rows"),
          log_file = log_file)

  # Check: do we have enough training data?
  if (nrow(target_train) < 10) {
    log_msg(paste0("WARNING: Only ", nrow(target_train),
                    " training observations for target-only at proportion=",
                    proportion, ". Results may be unreliable."),
            level = "WARN", log_file = log_file)
  }

  # --- Split target_train into sub-train/val for hyperparameter tuning --------
  # Use the same offset seed as cross_site_pooling so tuning splits are
  # comparable, but since the training data is different (target-only vs
  # combined), the actual split will differ due to different Plot_IDs.
  val_seed <- seed + 9999L
  set.seed(val_seed)

  # Use 85/15 train/val with NO inner test set -- the real test set is
  # target_test, already held out above.  For very small datasets, fall
  # back to 80/20.
  target_train_n_plots <- length(unique(target_train$Plot_ID))
  tv_config <- config
  if (target_train_n_plots < 6) {
    log_msg("Target-only: too few plots for standard split; using 80/20 train/val.",
            level = "WARN", log_file = log_file)
    tv_config$splitting$train_prop <- 0.80
    tv_config$splitting$val_prop   <- 0.20
    tv_config$splitting$test_prop  <- 0.0
  } else {
    tv_config$splitting$train_prop <- 0.85
    tv_config$splitting$val_prop   <- 0.15
    tv_config$splitting$test_prop  <- 0.0
  }

  inner_split <- safe_tryCatch(
    create_plot_aware_split(target_train, target_col, tv_config, seed = val_seed),
    context = "target_only_training: inner train/val split",
    log_file = log_file
  )

  if (is.null(inner_split)) {
    log_msg("target_only_training: inner train/val split failed. Aborting.",
            level = "ERROR", log_file = log_file)
    return(NULL)
  }

  X_train <- as.matrix(inner_split$train[, feature_cols, drop = FALSE])
  y_train <- inner_split$train[[target_col]]
  X_val   <- as.matrix(inner_split$val[, feature_cols, drop = FALSE])
  y_val   <- inner_split$val[[target_col]]
  X_test  <- as.matrix(target_test[, feature_cols, drop = FALSE])
  y_test  <- target_test[[target_col]]

  # --- Preprocess: train-only ---------------------------------
  pp <- preprocess_pipeline(X_train, X_val, X_test, config,
                            needs_scaling = FALSE)
  X_train_pp <- pp$X_train
  X_val_pp   <- pp$X_val
  X_test_pp  <- pp$X_test

  feature_names_pp <- colnames(X_train_pp)
  if (is.null(feature_names_pp)) {
    feature_names_pp <- paste0("V", seq_len(ncol(X_train_pp)))
  }

  # --- Set lm n_features_seq -------------------------------------------------
  p <- ncol(X_train_pp)
  config$models$lm$n_features_seq <- seq(
    config$models$lm$n_features_min %||% 5L,
    min(config$models$lm$n_features_max %||% 50L, p),
    by = config$models$lm$n_features_by %||% 5L
  )
  if (length(config$models$lm$n_features_seq) == 0) {
    config$models$lm$n_features_seq <- min(p, 5L)
  }

  # --- Train the models, evaluate on target_test ----------------------------
  all_results <- train_all_models(
    X_train       = X_train_pp,
    y_train       = y_train,
    X_val         = X_val_pp,
    y_val         = y_val,
    X_test        = X_test_pp,
    y_test        = y_test,
    feature_names = feature_names_pp,
    config        = config,
    log_file      = log_file
  )

  # --- Package results --------------------------------------------------------
  results <- list()
  model_names <- config$models$model_names %||%
    c("lasso", "ridge", "lm", "pls", "rf", "xgboost", "svm")
  test_plot_ids <- target_test[["Plot_ID"]]

  for (m in model_names) {
    if (!is.null(all_results[[m]])) {
      results[[m]] <- list(
        model_name     = m,
        test_metrics   = all_results[[m]]$test_metrics,
        predictions    = all_results[[m]]$test_preds,
        observed       = y_test,
        test_plot_ids  = test_plot_ids,
        proportion     = proportion,
        n_target_train = nrow(target_train),
        n_target_test  = nrow(target_test),
        n_source       = 0L,
        experiment     = "target_only"
      )
    }
  }

  results
}


###############################################################################
# END OF 07_shared_functions.R
###############################################################################
