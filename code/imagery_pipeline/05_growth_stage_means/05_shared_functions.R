###############################################################################
#                                                                             #
#   05_shared_functions.R                                                     #
#   Soybean Remote Sensing Pipeline -- Growth-stage mean models               #
#                                                                             #
#   Shared functions of the growth-stage mean models (step 05), also used     #
#   by the whole-season (06) and site-transfer (07) models.  They             #
#   implement Out-of-Fold (OOF) stacking: the meta-learner is trained only    #
#   on OOF predictions from the training data and never sees test-set         #
#   predictions during training.                                              #
#                                                                             #
#   Stacked Generalization (Wolpert, 1992):                                   #
#   -----------------------------------------------------------------------   #
#   If the base models were trained on the full training set and their        #
#   training-set predictions used as features for the meta-learner, the       #
#   meta-learner would see optimistically biased (overfit) predictions and    #
#   learn to exploit the overfitting rather than the predictive signal.       #
#                                                                             #
#   Out-of-Fold (OOF) predictions avoid this:                                 #
#   1. Partition training data into K folds (K=5, plot-aware).                #
#   2. For each fold k:                                                       #
#      - Train each base model on the OTHER K-1 folds.                        #
#      - Predict on the held-out fold k.                                      #
#   3. Concatenate: every training sample has ONE prediction per base         #
#      model, made when that sample was HELD OUT.                             #
#   4. Train the meta-learner on this OOF prediction matrix.                  #
#   5. For final test evaluation: retrain all base models on the FULL         #
#      training set, predict on test set, feed through meta-learner.          #
#                                                                             #
#   The meta-learner therefore never sees over-optimistic predictions and     #
#   learns how the base models complement each other.                         #
#                                                                             #
#   References:                                                               #
#     Wolpert, D.H. (1992). "Stacked generalization." Neural Networks,        #
#       5(2), 241-259.                                                        #
#     Breiman, L. (1996). "Stacked regressions." Machine Learning, 24,        #
#       49-64.                                                                #
#     van der Laan, M.J., Polley, E.C., & Hubbard, A.E. (2007). "Super        #
#       Learner." Statistical Applications in Genetics and Molecular          #
#       Biology, 6(1), Article 25.                                            #
#                                                                             #
#   Functions:                                                                #
#     prepare_growth_stage_mean_aggregation()   -- mean per growth stage      #
#     prepare_combined_growth_stage_aggregation() -- UAV+SAT merge            #
#     train_meta_learner()                     -- Ridge meta-learner          #
#     evaluate_stacked_ensemble()              -- test-set stacking eval      #
#     run_meta_modeling_pipeline()             -- full stacking pipeline      #
#     save_results()                    -- persist results to disk            #
#                                                                             #
#   Dependencies (must be sourced before this file):                          #
#     config/config.R                                                         #
#     R/utils_common.R                                                        #
#     R/utils_data.R                                                          #
#     R/utils_splitting.R                                                     #
#     R/utils_preprocessing.R                                                 #
#     R/utils_models.R                                                        #
#     R/utils_metrics.R                                                       #
#                                                                             #
#   Author:  Bishal G. Tamang                                                 #
#                                                                             #
###############################################################################


# =============================================================================
# prepare_growth_stage_mean_aggregation()
# =============================================================================
#' Aggregate Spectral Features by Growth Stage (Mean Only)
#'
#' Collapses multi-timepoint per-platform data to one row per plot by computing
#' the mean of each spectral feature within each growth stage, then
#' concatenating stage-specific columns with prefix tags (veg_, repro_, mat_).
#'
#' This approach handles unequal temporal sampling across platforms (e.g.,
#' SF_UAV has 26 TPs vs SF_SAT has 6 TPs) by reducing to a fixed number of
#' growth-stage summary values per feature, giving a balanced feature set
#' regardless of flight/acquisition frequency.
#'
#' All three stages (Vegetative, Reproductive, Maturity) are used for both
#' targets (peak_lai and yield).
#'
#' @param data        Data.frame.  Per-platform harmonized dataset with
#'   multiple rows per plot (one per timepoint).  Must contain Plot_ID, DAP,
#'   and either Growth_Stage column or DAP values to assign stages.
#' @param target_var  Character.  Target variable name ("yield" or "peak_lai").
#' @param config      List.  Pipeline configuration.  Uses:
#'   \code{config$data$growth_stages} for DAP boundaries,
#'   \code{config$data$metadata_cols} for feature identification.
#' @return  Data.frame with one row per Plot_ID.  Columns:
#'   Plot_ID, metadata, target, plus stage-prefixed features
#'   (e.g., veg_NDVI_Mean, repro_NDVI_Mean, mat_NDVI_Mean).

prepare_growth_stage_mean_aggregation <- function(data, target_var, config) {

  # --- Input validation -------------------------------------------------------
  if (!is.data.frame(data)) {
    stop("prepare_growth_stage_mean_aggregation: 'data' must be a data.frame.",
         call. = FALSE)
  }
  if (!target_var %in% colnames(data)) {
    stop("prepare_growth_stage_mean_aggregation: target variable '",
         target_var, "' not found in data.", call. = FALSE)
  }
  if (!"Plot_ID" %in% colnames(data)) {
    stop("prepare_growth_stage_mean_aggregation: 'Plot_ID' column required.",
         call. = FALSE)
  }
  if (!"DAP" %in% colnames(data)) {
    stop("prepare_growth_stage_mean_aggregation: 'DAP' column required.",
         call. = FALSE)
  }

  # --- Assign growth stage from DAP if not already present --------------------
  gs_def <- config$data$growth_stages
  if (is.null(gs_def)) {
    stop("prepare_growth_stage_mean_aggregation: config$data$growth_stages not defined.",
         call. = FALSE)
  }

  if (!"Growth_Stage" %in% colnames(data)) {
    log_msg("Assigning Growth_Stage from DAP using config boundaries.")
    data$Growth_Stage <- NA_character_
    for (stage_name in names(gs_def)) {
      stage <- gs_def[[stage_name]]
      mask <- data$DAP >= stage$dap_min & data$DAP <= stage$dap_max
      data$Growth_Stage[mask] <- stage$label
    }
    n_na <- sum(is.na(data$Growth_Stage))
    if (n_na > 0L) {
      log_msg(paste0("WARNING: ", n_na, " rows could not be assigned a growth stage."),
              level = "WARN")
    }
  }

  # --- Determine stages to use based on target ---------------------------------
  stage_map <- list(
    Vegetative   = "veg",
    Reproductive = "repro",
    Maturity     = "mat"
  )

  if (target_var == "peak_lai") {
    use_stages <- c("Vegetative", "Reproductive", "Maturity")
  } else {
    # yield and any other target: use all 3 stages
    use_stages <- c("Vegetative", "Reproductive", "Maturity")
  }

  log_msg(paste0("Growth-stage mean aggregation for target '", target_var,
                  "': using stages [", paste(use_stages, collapse = ", "), "]."))

  # --- Identify feature columns -----------------------------------------------
  feature_cols <- identify_feature_cols(data, config)
  numeric_mask <- vapply(data[, feature_cols, drop = FALSE], is.numeric,
                         logical(1))
  feature_cols <- feature_cols[numeric_mask]

  if (length(feature_cols) == 0L) {
    stop("prepare_growth_stage_mean_aggregation: no numeric feature columns found.",
         call. = FALSE)
  }

  log_msg(paste0("  ", length(feature_cols), " spectral features identified."))

  # --- Metadata columns to preserve (first value per plot) --------------------
  meta_keep <- c("BC3_ID", "Ortho_ID", "Loc_ID", "Spacing", "Leaf_type",
                 "Location", "Line")
  meta_keep <- intersect(meta_keep, colnames(data))

  # --- Get unique plots -------------------------------------------------------
  plots <- unique(data$Plot_ID)
  n_plots <- length(plots)

  # --- Aggregate per stage ----------------------------------------------------
  stage_dfs <- list()

  for (stage_label in use_stages) {
    prefix <- stage_map[[stage_label]]
    stage_data <- data[data$Growth_Stage == stage_label, , drop = FALSE]

    n_rows_stage <- nrow(stage_data)
    log_msg(paste0("  Stage '", stage_label, "' (prefix=", prefix,
                    "_): ", n_rows_stage, " rows across all plots."))

    # Pre-allocate matrix for this stage
    prefixed_names <- paste0(prefix, "_", feature_cols)
    stage_matrix <- matrix(NA_real_, nrow = n_plots, ncol = length(feature_cols))
    colnames(stage_matrix) <- prefixed_names

    for (i in seq_len(n_plots)) {
      idx <- which(stage_data$Plot_ID == plots[i])
      if (length(idx) == 0L) next

      plot_stage <- stage_data[idx, feature_cols, drop = FALSE]

      for (j in seq_along(feature_cols)) {
        vals <- plot_stage[[feature_cols[j]]]
        vals_clean <- vals[!is.na(vals)]
        if (length(vals_clean) > 0L) {
          m <- mean(vals_clean)
          if (is.finite(m)) {
            stage_matrix[i, j] <- m
          }
        }
      }
    }

    stage_dfs[[prefix]] <- as.data.frame(stage_matrix)
  }

  # --- Build metadata data.frame ----------------------------------------------
  meta_df <- data.frame(Plot_ID = plots, stringsAsFactors = FALSE)
  for (mc in meta_keep) {
    meta_df[[mc]] <- character(n_plots)
  }
  meta_df[[target_var]] <- numeric(n_plots)

  for (i in seq_len(n_plots)) {
    idx <- which(data$Plot_ID == plots[i])
    first_row <- data[idx[1L], , drop = FALSE]
    for (mc in meta_keep) {
      meta_df[[mc]][i] <- as.character(first_row[[mc]])
    }
    meta_df[[target_var]][i] <- first_row[[target_var]]
  }

  # --- Combine metadata + all stage columns -----------------------------------
  result <- meta_df
  for (prefix in names(stage_dfs)) {
    result <- cbind(result, stage_dfs[[prefix]])
  }

  # --- Replace any remaining Inf/NaN with NA ----------------------------------
  numeric_cols <- which(vapply(result, is.numeric, logical(1)))
  for (ci in numeric_cols) {
    bad <- !is.finite(result[[ci]]) & !is.na(result[[ci]])
    if (any(bad)) result[[ci]][bad] <- NA_real_
  }

  n_features_total <- sum(vapply(stage_dfs, ncol, integer(1)))
  log_msg(paste0("  Aggregation complete: ", n_plots, " plots x ",
                  n_features_total, " stage-prefixed features (",
                  length(use_stages), " stages x ", length(feature_cols),
                  " base features)."))

  result
}


# =============================================================================
# prepare_combined_growth_stage_aggregation()
# =============================================================================
#' Aggregate and Merge UAV + Satellite Features by Growth Stage
#'
#' Loads both per-platform harmonized datasets for a given location, runs
#' growth-stage mean aggregation on each, prefixes feature columns with the
#' platform tag (uav_ or sat_) to avoid name collisions, then inner-joins
#' by Plot_ID.  The result contains growth-stage features from BOTH platforms
#' in a single row per plot — the feature set for cross-platform stacking.
#'
#' This is early fusion: base models in the stacking ensemble see UAV and
#' Satellite features simultaneously, allowing them to learn cross-platform
#' complementarity.
#'
#' @param location    Character.  Location code ("SF" or "EF").
#' @param target_var  Character.  Target variable ("yield" or "peak_lai").
#' @param config      List.  Pipeline configuration.  Uses:
#'   \code{config$paths$data_processed} for file paths,
#'   \code{config$data$growth_stages}, \code{config$data$metadata_cols}.
#' @return  Data.frame with one row per Plot_ID (inner join of UAV and SAT).
#'   Feature columns are double-prefixed: uav_veg_*, uav_repro_*, uav_mat_*,
#'   sat_veg_*, sat_repro_*, sat_mat_*.

prepare_combined_growth_stage_aggregation <- function(location, target_var,
                                                       config) {

  # --- Load UAV data ---
  uav_file <- file.path(config$paths$data_processed,
                         paste0(location, "_UAV_harmonized.csv"))
  uav_data <- load_dataset(uav_file, name = paste0(location, "_UAV"))
  log_msg(paste0("Combined aggregation: loaded UAV data (",
                  nrow(uav_data), " rows)."))

  # --- Load Satellite data ---
  sat_file <- file.path(config$paths$data_processed,
                         paste0(location, "_SATELLITE_harmonized.csv"))
  sat_data <- load_dataset(sat_file, name = paste0(location, "_SATELLITE"))
  log_msg(paste0("Combined aggregation: loaded SATELLITE data (",
                  nrow(sat_data), " rows)."))

  # --- Remove NA target from each ---
  for (src_name in c("UAV", "SATELLITE")) {
    d <- if (src_name == "UAV") uav_data else sat_data
    na_mask <- is.na(d[[target_var]])
    if (any(na_mask)) {
      log_msg(paste0("  ", src_name, ": removed ", sum(na_mask),
                      " rows with NA in '", target_var, "'."))
      d <- d[!na_mask, , drop = FALSE]
    }
    if (src_name == "UAV") uav_data <- d else sat_data <- d
  }

  # --- Aggregate each platform separately ---
  uav_agg <- prepare_growth_stage_mean_aggregation(uav_data, target_var, config)
  sat_agg <- prepare_growth_stage_mean_aggregation(sat_data, target_var, config)

  # --- Identify feature columns (stage-prefixed) in each ---
  meta_cols <- c("Plot_ID", "BC3_ID", "Ortho_ID", "Loc_ID", "Spacing",
                 "Leaf_type", "Location", "Line", target_var)
  meta_cols <- intersect(meta_cols, colnames(uav_agg))

  uav_feat_cols <- setdiff(colnames(uav_agg), meta_cols)
  sat_feat_cols <- setdiff(colnames(sat_agg), meta_cols)

  # --- Add platform prefix to feature columns ---
  uav_renamed <- uav_agg
  colnames(uav_renamed)[colnames(uav_renamed) %in% uav_feat_cols] <-
    paste0("uav_", uav_feat_cols)

  sat_renamed <- sat_agg
  colnames(sat_renamed)[colnames(sat_renamed) %in% sat_feat_cols] <-
    paste0("sat_", sat_feat_cols)

  # Keep only Plot_ID + platform-prefixed features from satellite
  sat_feat_only <- sat_renamed[, c("Plot_ID",
                                    paste0("sat_", sat_feat_cols)),
                                drop = FALSE]

  # --- Inner join by Plot_ID ---
  merged <- merge(uav_renamed, sat_feat_only, by = "Plot_ID")

  n_uav_feat <- length(uav_feat_cols)
  n_sat_feat <- length(sat_feat_cols)
  n_total    <- n_uav_feat + n_sat_feat

  log_msg(paste0("Combined aggregation complete: ",
                  nrow(merged), " plots (inner join) x ",
                  n_total, " features (",
                  n_uav_feat, " UAV + ", n_sat_feat, " SAT)."))

  if (nrow(merged) == 0L) {
    stop("prepare_combined_growth_stage_aggregation: ",
         "inner join produced 0 plots. No shared Plot_IDs between UAV and SAT.",
         call. = FALSE)
  }

  merged
}


# =============================================================================
# process_oof_fold_task()
# =============================================================================
#' Process a Single OOF Fold Task (for parallel dispatch)
#'
#' Handles preprocessing, model training, and prediction for one fold of one
#' rep.  Designed to be called via mclapply in a flat (rep, fold) dispatch.
#'
#' @param train_data_rep  data.frame -- the rep's training data (train + val)
#' @param fold_info       list with $train_idx and $val_idx (from create_kfold_splits)
#' @param fold_k          integer -- fold number (1..K)
#' @param feature_cols    character vector of feature column names
#' @param target_col      character -- target variable name
#' @param model_names     character vector of model names to train
#' @param config          list -- pipeline configuration
#' @param oof_seed        integer -- OOF seed for inner split determinism
#' @return list with fold_k, val_idx, model_predictions, model_successes, failures

process_oof_fold_task <- function(train_data_rep, fold_info, fold_k,
                                  feature_cols, target_col, model_names,
                                  config, oof_seed) {

  inner_train_idx <- fold_info$train_idx
  inner_val_idx   <- fold_info$val_idx

  inner_train_data <- train_data_rep[inner_train_idx, , drop = FALSE]
  inner_val_data   <- train_data_rep[inner_val_idx,   , drop = FALSE]

  # --- Inner validation sub-split for HP tuning ---
  inner_val_seed <- oof_seed + fold_k * 100L
  inner_split <- safe_tryCatch(
    create_plot_aware_split(
      data       = inner_train_data,
      target_var = target_col,
      config     = list(splitting = list(
        train_prop      = 0.80,
        val_prop        = 0.15,
        n_strata_bins   = config$splitting$n_strata_bins %||% 5L,
        min_per_stratum = config$splitting$min_per_stratum %||% 3L
      )),
      seed = inner_val_seed
    ),
    context = paste0("OOF fold ", fold_k, " inner split")
  )

  if (is.null(inner_split)) {
    X_inner_train <- as.matrix(inner_train_data[, feature_cols, drop = FALSE])
    y_inner_train <- inner_train_data[[target_col]]
    X_inner_val   <- X_inner_train
    y_inner_val   <- y_inner_train
  } else {
    X_inner_train <- as.matrix(inner_split$train[, feature_cols, drop = FALSE])
    y_inner_train <- inner_split$train[[target_col]]
    X_inner_val   <- as.matrix(inner_split$val[, feature_cols, drop = FALSE])
    y_inner_val   <- inner_split$val[[target_col]]
    if (nrow(inner_split$test) > 0L) {
      X_inner_train <- rbind(
        X_inner_train,
        as.matrix(inner_split$test[, feature_cols, drop = FALSE])
      )
      y_inner_train <- c(y_inner_train, inner_split$test[[target_col]])
    }
  }

  # --- Preprocess: impute + remove NZV ---
  X_heldout <- as.matrix(inner_val_data[, feature_cols, drop = FALSE])

  preproc_result <- safe_tryCatch(
    {
      impute_result <- impute_missing_trainonly(
        X_train = X_inner_train, X_val = X_inner_val, X_test = X_heldout,
        method  = config$preprocessing$imputation_method %||% "median"
      )
      nzv_result <- remove_nzv_trainonly(
        X_train    = impute_result$X_train,
        X_val      = impute_result$X_val,
        X_test     = impute_result$X_test,
        freq_cut   = config$preprocessing$nzv_freq_cut %||% (95 / 5),
        unique_cut = config$preprocessing$nzv_unique_cut %||% 10
      )
      list(X_train = nzv_result$X_train, X_val = nzv_result$X_val,
           X_test  = nzv_result$X_test,
           n_features_remaining = ncol(nzv_result$X_train))
    },
    context = paste0("OOF fold ", fold_k, " preprocessing")
  )

  # Initialize return structures
  model_predictions <- list()
  model_successes   <- setNames(integer(length(model_names)), model_names)
  failures <- data.frame(model = character(0), fold = integer(0),
                         error_message = character(0),
                         stringsAsFactors = FALSE)

  if (is.null(preproc_result) || preproc_result$n_features_remaining == 0L) {
    for (m in model_names) {
      failures <- rbind(failures, data.frame(
        model = m, fold = fold_k,
        error_message = "Preprocessing failed or zero features remaining",
        stringsAsFactors = FALSE))
    }
    return(list(fold_k = fold_k, val_idx = inner_val_idx,
                model_predictions = model_predictions,
                model_successes = model_successes, failures = failures))
  }

  X_inner_train_pp <- preproc_result$X_train
  X_inner_val_pp   <- preproc_result$X_val
  X_heldout_pp     <- preproc_result$X_test

  # --- Train each model and predict on held-out fold ---
  train_fns <- list(
    lasso = train_lasso, ridge = train_ridge, lm = train_lm,
    pls = train_pls, rf = train_rf, xgboost = train_xgboost,
    svm = train_svm
  )

  for (m in model_names) {
    model_result <- safe_tryCatch(
      {
        trained <- train_fns[[m]](
          X_train = X_inner_train_pp, y_train = y_inner_train,
          X_val   = X_inner_val_pp,   y_val   = y_inner_val,
          config  = config
        )
        predict_model(trained, X_heldout_pp, m)
      },
      context = paste0("OOF fold ", fold_k, " model ", toupper(m))
    )

    if (!is.null(model_result)) {
      model_predictions[[m]] <- model_result
      model_successes[m] <- 1L
    } else {
      failures <- rbind(failures, data.frame(
        model = m, fold = fold_k,
        error_message = "Model training or prediction failed",
        stringsAsFactors = FALSE))
    }
  }

  list(fold_k = fold_k, val_idx = inner_val_idx,
       model_predictions = model_predictions,
       model_successes = model_successes, failures = failures)
}


# =============================================================================
# train_meta_learner()
# =============================================================================
#' Train a Meta-Learner on OOF Predictions
#'
#' The meta-learner combines OOF predictions from base models into a single
#' ensemble prediction.  Two meta-learner types are supported:
#'
#' 1. "ridge": Ridge regression (L2-regularized linear combination of base
#'    model predictions).  This is the classic stacking combiner (Breiman
#'    1996).  Ridge handles multicollinearity among base models gracefully.
#'    Lambda is selected via internal cross-validation (cv.glmnet).
#'
#' 2. "rf": Random Forest applied to the base model prediction matrix.
#'    This allows the meta-learner to capture non-linear interactions among
#'    base models (e.g., "use RF prediction when LASSO prediction is low").
#'    Fixed at ntree=500 for stability.
#'
#' @param oof_matrix  Numeric matrix (N_train x n_models) of out-of-fold
#'   predictions.
#' @param actual_values  Numeric vector of length N_train.  The actual target
#'   values for the training samples.
#' @param meta_type  Character.  One of "ridge" or "rf".
#' @param config  List.  The full pipeline configuration.
#' @param log_file  Character or NULL.  Path to log file.
#' @return A list with:
#'   \describe{
#'     \item{model}{The trained meta-learner model object.}
#'     \item{meta_type}{Character. "ridge" or "rf".}
#'     \item{model_names}{Character vector of base model names (column names
#'       of the OOF matrix used for training).}
#'     \item{training_metrics}{Named list of metrics (R2, RMSE, etc.) on
#'       the OOF training fit (for diagnostics only -- not for model
#'       selection).}
#'     \item{coefficients}{For ridge: the meta-learner coefficients showing
#'       each base model's weight.  For rf: NULL (use importance instead).}
#'     \item{importance}{For rf: the %IncMSE importance of each base model.
#'       For ridge: the absolute coefficient values.}
#'   }

train_meta_learner <- function(oof_matrix, actual_values, meta_type,
                                config, log_file = NULL) {

  # ---------------------------------------------------------------------------
  # Input validation
  # ---------------------------------------------------------------------------
  if (!is.matrix(oof_matrix) || !is.numeric(oof_matrix)) {
    stop("train_meta_learner: 'oof_matrix' must be a numeric matrix.",
         call. = FALSE)
  }
  if (!is.numeric(actual_values) || length(actual_values) != nrow(oof_matrix)) {
    stop("train_meta_learner: 'actual_values' must be numeric with length ",
         "matching nrow(oof_matrix).", call. = FALSE)
  }
  meta_type <- match.arg(meta_type, c("ridge", "rf"))

  n_models <- ncol(oof_matrix)
  if (n_models < 1L) {
    stop("train_meta_learner: oof_matrix has 0 columns (no base models).",
         call. = FALSE)
  }

  base_model_names <- colnames(oof_matrix)
  if (is.null(base_model_names)) {
    base_model_names <- paste0("model_", seq_len(n_models))
    colnames(oof_matrix) <- base_model_names
  }

  log_msg(paste0("[META] Training ", toupper(meta_type),
                  " meta-learner on OOF matrix: ",
                  nrow(oof_matrix), " samples x ",
                  n_models, " base models."),
          log_file = log_file)

  # ---------------------------------------------------------------------------
  # Handle NAs in OOF matrix
  # ---------------------------------------------------------------------------
  # Some base models may have failed in some folds, leaving NAs.
  # Strategy: remove rows with ANY NA for meta-learner training.
  # This is conservative but ensures clean training data.
  complete_mask <- complete.cases(oof_matrix) & !is.na(actual_values)
  n_complete <- sum(complete_mask)

  if (n_complete < 10L) {
    stop("[META] Only ", n_complete,
         " complete rows in OOF matrix. Need at least 10 for meta-learner.",
         call. = FALSE)
  }

  if (n_complete < nrow(oof_matrix)) {
    n_dropped <- nrow(oof_matrix) - n_complete
    log_msg(paste0("[META] Dropped ", n_dropped, " rows with NA from OOF ",
                    "matrix (", n_complete, " remain)."),
            level = "WARN", log_file = log_file)
  }

  X_meta <- oof_matrix[complete_mask, , drop = FALSE]
  y_meta <- actual_values[complete_mask]

  # ---------------------------------------------------------------------------
  # Train the meta-learner
  # ---------------------------------------------------------------------------
  meta_model    <- NULL
  coefficients  <- NULL
  importance    <- NULL

  if (meta_type == "ridge") {
    # -------------------------------------------------------------------------
    # RIDGE META-LEARNER (L2-regularized linear combination)
    # -------------------------------------------------------------------------
    # cv.glmnet with alpha=0 performs internal K-fold CV to select lambda.
    # We use nfolds=5 for the internal CV.
    #
    # Why Ridge (not OLS)?
    #   Base model predictions are often highly correlated (e.g., LASSO and
    #   Ridge predictions are similar).  OLS would be unstable due to
    #   multicollinearity.  Ridge regularization stabilizes the weights.
    #
    # Why not constrain weights to be non-negative?
    #   Breiman (1996) combined the base models with non-negative least
    #   squares.  Here the weights are not constrained: Ridge regularization
    #   keeps them stable, and negative weights are allowed.
    # -------------------------------------------------------------------------
    meta_model <- glmnet::cv.glmnet(
      x      = X_meta,
      y      = y_meta,
      alpha  = 0,           # Ridge (L2 penalty)
      nfolds = min(5L, n_complete),  # Internal CV for lambda selection
      type.measure = "mse"  # Minimize MSE
    )

    # Extract coefficients at lambda.min (the lambda with lowest CV error)
    coef_vec <- as.numeric(coef(meta_model, s = "lambda.min"))
    names(coef_vec) <- c("(Intercept)", base_model_names)
    coefficients <- coef_vec
    importance <- abs(coef_vec[-1])  # Exclude intercept; use |coef| as importance
    names(importance) <- base_model_names

    # Training fit for diagnostics
    train_preds <- as.numeric(
      predict(meta_model, newx = X_meta, s = "lambda.min")
    )

    log_msg(paste0("[META] Ridge meta-learner trained. Best lambda=",
                    sprintf("%.6f", meta_model$lambda.min),
                    ". Coefficients: ",
                    paste(base_model_names, "=",
                          sprintf("%.4f", coef_vec[-1]),
                          collapse = ", ")),
            log_file = log_file)

  } else if (meta_type == "rf") {
    # -------------------------------------------------------------------------
    # RANDOM FOREST META-LEARNER (non-linear combiner)
    # -------------------------------------------------------------------------
    # A small RF (ntree=500) trained on the N x M OOF matrix.
    # This can capture:
    #   - Non-linear relationships between base model predictions and y
    #   - Interactions between base models (e.g., "trust XGBoost more when
    #     LASSO and Ridge disagree")
    #
    # Note: with only M features (one per base model), RF is fast.
    # We use mtry = max(1, floor(M/3)) as a reasonable default for
    # regression with small p.
    # -------------------------------------------------------------------------
    mtry_meta <- max(1L, floor(n_models / 3))

    meta_model <- randomForest::randomForest(
      x          = X_meta,
      y          = y_meta,
      ntree      = 500L,
      mtry       = mtry_meta,
      importance = TRUE
    )

    # Extract %IncMSE importance
    imp_mat <- randomForest::importance(meta_model)
    if ("%IncMSE" %in% colnames(imp_mat)) {
      importance <- imp_mat[, "%IncMSE"]
    } else {
      importance <- imp_mat[, 1]
    }
    names(importance) <- base_model_names

    # Training fit for diagnostics
    train_preds <- as.numeric(predict(meta_model, newdata = X_meta))

    log_msg(paste0("[META] RF meta-learner trained. ntree=500, mtry=",
                    mtry_meta,
                    ". Base model importance (%IncMSE): ",
                    paste(base_model_names, "=",
                          sprintf("%.2f", importance),
                          collapse = ", ")),
            log_file = log_file)
  }

  # ---------------------------------------------------------------------------
  # Compute training diagnostics (for reporting, NOT model selection)
  # ---------------------------------------------------------------------------
  training_metrics <- safe_tryCatch(
    calc_all_metrics(y_meta, train_preds),
    context  = paste0("META training metrics for ", meta_type),
    log_file = log_file
  )

  if (!is.null(training_metrics)) {
    log_msg(paste0("[META] Training fit: R2=",
                    sprintf("%.4f", training_metrics$R2),
                    ", RMSE=", sprintf("%.4f", training_metrics$RMSE)),
            log_file = log_file)
  }

  # ---------------------------------------------------------------------------
  # Return
  # ---------------------------------------------------------------------------
  list(
    model            = meta_model,
    meta_type        = meta_type,
    model_names      = base_model_names,
    training_metrics = training_metrics,
    coefficients     = coefficients,
    importance       = importance
  )
}


# =============================================================================
# evaluate_stacked_ensemble()
# =============================================================================
#' Evaluate a Stacked Ensemble on the Test Set
#'
#' This function:
#' 1. RETRAINS all base models on the FULL training data (not the OOF folds).
#'    This is because the final deployed model should use all available
#'    training data for maximum performance.
#' 2. Generates test-set predictions from each retrained base model.
#' 3. Feeds the test-set prediction matrix through the trained meta-learner.
#' 4. Computes metrics on the test set.
#'
#' The meta-learner was trained on out-of-fold predictions, not on test-set
#' predictions.  The test set is used only for evaluation, never for training.
#'
#' @param train_data  Data.frame.  The FULL training set (same data used for
#'   OOF generation).
#' @param test_data   Data.frame.  The held-out test set.
#' @param feature_cols  Character vector.  Feature column names.
#' @param target_col  Character.  Target variable name.
#' @param meta_model_result  List.  Output of train_meta_learner().
#' @param config  List.  The full pipeline configuration.
#' @param log_file  Character or NULL.
#' @return A list with:
#'   \describe{
#'     \item{stacked_metrics}{Named list of test-set metrics for the stacked
#'       ensemble (R2, RMSE, MAE, etc.).}
#'     \item{stacked_predictions}{Numeric vector. Stacked ensemble predictions
#'       on the test set.}
#'     \item{base_model_predictions}{Named list. Each element is a numeric
#'       vector of test-set predictions from one retrained base model.}
#'     \item{base_model_metrics}{Named list. Each element is the test-set
#'       metrics from one base model (for comparison with stacking).}
#'     \item{test_prediction_matrix}{Numeric matrix (N_test x n_models).
#'       The base model predictions on the test set that were fed through
#'       the meta-learner.}
#'   }

evaluate_stacked_ensemble <- function(train_data, test_data, feature_cols,
                                       target_col, meta_model_result,
                                       config, log_file = NULL) {

  # ---------------------------------------------------------------------------
  # Input validation
  # ---------------------------------------------------------------------------
  if (!is.data.frame(train_data) || !is.data.frame(test_data)) {
    stop("evaluate_stacked_ensemble: train_data and test_data must be data.frames.",
         call. = FALSE)
  }
  meta_type      <- meta_model_result$meta_type
  base_model_names <- meta_model_result$model_names
  n_models       <- length(base_model_names)
  n_test         <- nrow(test_data)

  log_msg(paste0("[EVAL] Evaluating stacked ensemble (", toupper(meta_type),
                  ") on test set: ", n_test, " samples, ",
                  n_models, " base models."),
          log_file = log_file)

  # ---------------------------------------------------------------------------
  # Step 1: Preprocess training and test data together (train stats only)
  # ---------------------------------------------------------------------------
  X_train_full <- as.matrix(train_data[, feature_cols, drop = FALSE])
  y_train_full <- train_data[[target_col]]
  X_test       <- as.matrix(test_data[, feature_cols, drop = FALSE])
  y_test       <- test_data[[target_col]]

  # Create an internal validation split from training data for HP tuning
  inner_val_seed <- config$reproducibility$master_seed + 9999L
  if (is.null(config$reproducibility$master_seed)) inner_val_seed <- 42L + 9999L

  inner_split <- safe_tryCatch(
    create_plot_aware_split(
      data       = train_data,
      target_var = target_col,
      config     = list(splitting = list(
        train_prop      = 0.80,
        val_prop        = 0.15,
        n_strata_bins   = config$splitting$n_strata_bins %||% 5L,
        min_per_stratum = config$splitting$min_per_stratum %||% 3L
      )),
      seed = inner_val_seed
    ),
    context  = "Stacked ensemble final retraining inner split",
    log_file = log_file
  )

  if (is.null(inner_split)) {
    # Fallback: use training data for both train and val
    log_msg("[EVAL] Inner split failed. Using full training data for HP tuning.",
            level = "WARN", log_file = log_file)
    X_hp_train <- X_train_full
    y_hp_train <- y_train_full
    X_hp_val   <- X_train_full
    y_hp_val   <- y_train_full
  } else {
    X_hp_train <- as.matrix(inner_split$train[, feature_cols, drop = FALSE])
    y_hp_train <- inner_split$train[[target_col]]
    X_hp_val   <- as.matrix(inner_split$val[, feature_cols, drop = FALSE])
    y_hp_val   <- inner_split$val[[target_col]]
    # Merge test portion back into training for maximum data
    if (nrow(inner_split$test) > 0L) {
      X_hp_train <- rbind(
        X_hp_train,
        as.matrix(inner_split$test[, feature_cols, drop = FALSE])
      )
      y_hp_train <- c(y_hp_train, inner_split$test[[target_col]])
    }
  }

  # Preprocess: imputation + NZV (train stats only)
  impute_result <- impute_missing_trainonly(
    X_train = X_hp_train,
    X_val   = X_hp_val,
    X_test  = X_test,
    method  = config$preprocessing$imputation_method %||% "median"
  )
  X_hp_train <- impute_result$X_train
  X_hp_val   <- impute_result$X_val
  X_test_pp  <- impute_result$X_test

  nzv_result <- remove_nzv_trainonly(
    X_train    = X_hp_train,
    X_val      = X_hp_val,
    X_test     = X_test_pp,
    freq_cut   = config$preprocessing$nzv_freq_cut %||% (95 / 5),
    unique_cut = config$preprocessing$nzv_unique_cut %||% 10
  )
  X_hp_train <- nzv_result$X_train
  X_hp_val   <- nzv_result$X_val
  X_test_pp  <- nzv_result$X_test

  if (ncol(X_hp_train) == 0L) {
    stop("[EVAL] No features remain after preprocessing.", call. = FALSE)
  }

  # ---------------------------------------------------------------------------
  # Step 2: Retrain ALL base models on the FULL training data
  # ---------------------------------------------------------------------------
  # The base models are retrained on (X_hp_train, y_hp_train) with
  # (X_hp_val, y_hp_val) for hyperparameter selection.
  # Then test predictions are made on X_test_pp.

  train_fns <- list(
    lasso   = train_lasso,
    ridge   = train_ridge,
    lm      = train_lm,
    pls     = train_pls,
    rf      = train_rf,
    xgboost = train_xgboost,
    svm     = train_svm
  )

  test_pred_matrix <- matrix(NA_real_,
                             nrow = n_test,
                             ncol = n_models,
                             dimnames = list(NULL, base_model_names))

  base_model_predictions <- setNames(vector("list", n_models), base_model_names)
  base_model_metrics     <- setNames(vector("list", n_models), base_model_names)

  for (m in base_model_names) {
    model_result <- safe_tryCatch(
      {
        trained <- train_fns[[m]](
          X_train = X_hp_train,
          y_train = y_hp_train,
          X_val   = X_hp_val,
          y_val   = y_hp_val,
          config  = config
        )
        preds <- predict_model(trained, X_test_pp, m)
        metrics <- calc_all_metrics(y_test, preds)

        list(preds = preds, metrics = metrics)
      },
      context  = paste0("EVAL retraining ", toupper(m)),
      log_file = log_file
    )

    if (!is.null(model_result)) {
      test_pred_matrix[, m]     <- model_result$preds
      base_model_predictions[[m]] <- model_result$preds
      base_model_metrics[[m]]     <- model_result$metrics

      log_msg(paste0("[EVAL] ", toupper(m), " retrained. Test R2=",
                      sprintf("%.4f", model_result$metrics$R2),
                      ", RMSE=", sprintf("%.4f", model_result$metrics$RMSE)),
              log_file = log_file)
    } else {
      log_msg(paste0("[EVAL] ", toupper(m),
                      " FAILED during retraining. Test predictions will be NA."),
              level = "WARN", log_file = log_file)
    }
  }

  # ---------------------------------------------------------------------------
  # Step 3: Feed test prediction matrix through the meta-learner
  # ---------------------------------------------------------------------------
  # Handle NAs: if any base model failed, its column is NA.
  # For the meta-learner to produce valid predictions, we need complete rows.
  complete_test_mask <- complete.cases(test_pred_matrix)

  stacked_predictions <- rep(NA_real_, n_test)

  if (sum(complete_test_mask) > 0L) {
    X_meta_test <- test_pred_matrix[complete_test_mask, , drop = FALSE]

    if (meta_type == "ridge") {
      stacked_predictions[complete_test_mask] <- as.numeric(
        predict(meta_model_result$model,
                newx = X_meta_test,
                s    = "lambda.min")
      )
    } else if (meta_type == "rf") {
      stacked_predictions[complete_test_mask] <- as.numeric(
        predict(meta_model_result$model, newdata = X_meta_test)
      )
    }
  }

  if (sum(!complete_test_mask) > 0L) {
    log_msg(paste0("[EVAL] WARNING: ", sum(!complete_test_mask),
                    " test samples have NA base-model predictions. ",
                    "Stacked predictions will be NA for these samples."),
            level = "WARN", log_file = log_file)
  }

  # ---------------------------------------------------------------------------
  # Step 4: Compute stacked ensemble metrics
  # ---------------------------------------------------------------------------
  valid_mask <- !is.na(stacked_predictions) & !is.na(y_test)

  if (sum(valid_mask) >= 5L) {
    stacked_metrics <- calc_all_metrics(
      y_test[valid_mask],
      stacked_predictions[valid_mask]
    )

    log_msg(paste0("[EVAL] STACKED (", toupper(meta_type), ") test metrics: ",
                    "R2=", sprintf("%.4f", stacked_metrics$R2),
                    ", RMSE=", sprintf("%.4f", stacked_metrics$RMSE)),
            log_file = log_file)
  } else {
    stacked_metrics <- list(R2 = NA_real_, RMSE = NA_real_, MAE = NA_real_,
                           Bias = NA_real_, MAPE = NA_real_, NRMSE = NA_real_,
                           n_obs = sum(valid_mask))
    log_msg("[EVAL] Too few valid stacked predictions for metrics.",
            level = "WARN", log_file = log_file)
  }

  # ---------------------------------------------------------------------------
  # Return
  # ---------------------------------------------------------------------------
  list(
    stacked_metrics        = stacked_metrics,
    stacked_predictions    = stacked_predictions,
    base_model_predictions = base_model_predictions,
    base_model_metrics     = base_model_metrics,
    test_prediction_matrix = test_pred_matrix,
    test_observed          = y_test,
    test_plot_ids          = test_data[["Plot_ID"]]
  )
}


# =============================================================================
# run_meta_modeling_pipeline()
# =============================================================================
#' Run the full stacking pipeline (growth-stage mean and whole-season models)
#'
#' For each of N_REPS repetitions:
#'   1. Create an outer plot-aware train (70%) / val (15%) / test (15%) split,
#'      then merge train + val into a single ~85% training set.  OOF handles
#'      internal validation, so no separate validation set is needed.  The
#'      effective outer split is ~85% train / ~15% test.
#'   2. Generate OOF predictions on the training data.
#'   3. Train the meta-learners of config$meta_modeling$meta_learners
#'      (ridge; ridge and RF when NULL) on the OOF matrix.
#'   4. Evaluate the stacked ensembles on the test set.
#'   5. Also evaluate individual base models (retrained on full training)
#'      for comparison.
#'   6. Compare the stacked ensembles with the best individual model.
#'
#' @param data  Data.frame.  The full dataset (harmonized / aggregated).
#' @param dataset_name  Character.  Descriptive name for this dataset.
#' @param target_var  Character.  Name of the target variable column.
#' @param config  List.  Full pipeline configuration.
#' @param log_file  Character or NULL.
#' @return A list with:
#'   \describe{
#'     \item{rep_results}{List of per-repetition results, each containing
#'       stacking metrics for both meta-learner types and base model metrics.}
#'     \item{summary}{Data.frame comparing the stacked ensembles and the best
#'       individual model across reps (mean, sd, CI for R2 and RMSE).}
#'     \item{base_model_contributions}{Per-meta-learner summary of base model
#'       weights/importance.}
#'     \item{stacking_benefit}{Logical and numeric summary of whether stacking
#'       outperforms the best individual model.}
#'     \item{config_snapshot}{The config used.}
#'   }

run_meta_modeling_pipeline <- function(data, dataset_name, target_var,
                                        config, log_file = NULL,
                                        platform = NULL,
                                        checkpoint_dir = NULL) {

  # ---------------------------------------------------------------------------
  # Input validation
  # ---------------------------------------------------------------------------
  if (!is.data.frame(data)) {
    stop("run_meta_modeling_pipeline: 'data' must be a data.frame.",
         call. = FALSE)
  }
  if (!target_var %in% colnames(data)) {
    stop("run_meta_modeling_pipeline: target '", target_var,
         "' not in data.", call. = FALSE)
  }
  required_cols <- c("Plot_ID", "Spacing", "Leaf_type")
  missing_cols <- setdiff(required_cols, colnames(data))
  if (length(missing_cols) > 0L) {
    stop("run_meta_modeling_pipeline: missing columns: ",
         paste(missing_cols, collapse = ", "), call. = FALSE)
  }

  # --- Exclude donor-parent checks (713A, 745) --------------------------------
  data <- filter_donor_checks(data, config)

  n_reps <- config$splitting$n_reps
  if (is.null(n_reps) || n_reps < 1L) n_reps <- 50L

  meta_learner_types <- config$meta_modeling$meta_learners
  if (is.null(meta_learner_types)) meta_learner_types <- c("ridge", "rf")

  # Identify feature columns
  feature_cols <- identify_feature_cols(data, config)
  if (length(feature_cols) == 0L) {
    stop("run_meta_modeling_pipeline: no feature columns identified.",
         call. = FALSE)
  }

  log_msg(paste0("=== Stacking pipeline: ", dataset_name,
                  " | target=", target_var,
                  " | n_reps=", n_reps,
                  " | n_obs=", nrow(data),
                  " | n_features=", length(feature_cols),
                  " | meta_learners=", paste(meta_learner_types, collapse = ","),
                  " ==="),
          log_file = log_file)

  # ---------------------------------------------------------------------------
  # Initialize collectors
  # ---------------------------------------------------------------------------
  rep_results <- vector("list", n_reps)

  pipeline_start <- proc.time()

  # ---------------------------------------------------------------------------
  # Checkpoint setup: save intermediate results so a crashed job can resume
  # ---------------------------------------------------------------------------
  cp_path <- NULL
  if (!is.null(checkpoint_dir)) {
    ensure_dir(checkpoint_dir)
    cp_prefix <- paste0(gsub("[^A-Za-z0-9_.-]", "_", dataset_name),
                         "_", target_var)
    cp_path <- file.path(checkpoint_dir,
                          paste0(cp_prefix, "_checkpoint.rds"))
  }

  # --- OOF config (needed for flat fold dispatch) ----------------------------
  n_folds_oof <- config$meta_modeling$n_folds_oof
  if (is.null(n_folds_oof) || n_folds_oof < 2L) n_folds_oof <- 5L
  oof_seed <- config$reproducibility$master_seed + 7777L
  if (is.null(config$reproducibility$master_seed)) oof_seed <- 42L + 7777L
  model_names <- config$models$model_names %||%
    c("lasso", "ridge", "lm", "pls", "rf", "xgboost", "svm")

  # Dynamic LM config
  p <- length(feature_cols)
  lm_min <- config$models$lm$n_features_min %||% 5L
  lm_max <- config$models$lm$n_features_max %||% 50L
  lm_by  <- config$models$lm$n_features_by  %||% 5L
  config$models$lm$n_features_seq <- seq(from = min(lm_min, p),
                                          to   = min(lm_max, p),
                                          by   = lm_by)
  if (length(config$models$lm$n_features_seq) == 0L) {
    config$models$lm$n_features_seq <- min(p, lm_min)
  }

  # Fold-level checkpoint path (lives alongside the main checkpoint)
  fold_cp_path <- NULL
  if (!is.null(cp_path)) {
    fold_cp_path <- sub("_checkpoint\\.rds$", "_fold_checkpoint.rds", cp_path)
  }

  # --- Resume from checkpoint if available -----------------------------------
  start_rep <- 1L
  fold_checkpoint <- NULL
  if (!is.null(cp_path) && file.exists(cp_path)) {
    cp_data <- tryCatch(readRDS(cp_path), error = function(e) NULL)
    if (!is.null(cp_data) && !is.null(cp_data$rep_results)) {
      completed <- which(!vapply(cp_data$rep_results, is.null, logical(1)))
      if (length(completed) > 0L) {
        last_done <- max(completed)
        rep_results[seq_len(last_done)] <- cp_data$rep_results[seq_len(last_done)]
        start_rep <- last_done + 1L
        log_msg(paste0("Resumed from checkpoint: ", last_done,
                        " reps already completed. Starting from rep ",
                        start_rep, "."),
                log_file = log_file)
      }
    }
  }
  # Also check for a partial fold-level checkpoint (crashed mid-Step B)
  if (!is.null(fold_cp_path) && file.exists(fold_cp_path)) {
    fold_checkpoint <- tryCatch(readRDS(fold_cp_path), error = function(e) NULL)
    if (!is.null(fold_checkpoint) && identical(fold_checkpoint$stage, "folds")) {
      log_msg(paste0("Resumed fold-level checkpoint: ",
                      length(fold_checkpoint$completed),
                      " fold tasks already completed."),
              log_file = log_file)
    } else {
      fold_checkpoint <- NULL
    }
  }

  # ---------------------------------------------------------------------------
  # Parallel setup: use mclapply across available SLURM CPUs
  # ---------------------------------------------------------------------------
  n_cores <- as.integer(Sys.getenv("SLURM_CPUS_PER_TASK", unset = "1"))

  # ===========================================================================
  # STEP A: Pre-compute splits (sequential, fast)
  # ===========================================================================
  if (start_rep <= n_reps) {
    remaining_reps <- start_rep:n_reps

    train_data_reps <- vector("list", n_reps)
    test_data_reps  <- vector("list", n_reps)
    fold_lists      <- vector("list", n_reps)

    log_msg(paste0("Step A: Pre-computing splits for ", length(remaining_reps),
                    " reps ..."),
            log_file = log_file)
    step_a_t0 <- proc.time()

    for (rep_id in remaining_reps) {
      seed <- get_rep_seed(rep_id, config)

      outer_split <- safe_tryCatch(
        create_plot_aware_split(
          data       = data,
          target_var = target_var,
          config     = list(splitting = list(
            train_prop      = 0.70,
            val_prop        = 0.15,
            n_strata_bins   = config$splitting$n_strata_bins %||% 5L,
            min_per_stratum = config$splitting$min_per_stratum %||% 3L
          )),
          seed = seed
        ),
        context = paste0("Stacking rep ", rep_id, " outer split")
      )

      if (is.null(outer_split)) {
        log_msg(paste0("  Rep ", rep_id, ": outer split failed. Skipping."),
                level = "WARN", log_file = log_file)
        next
      }

      train_data_rep <- rbind(outer_split$train, outer_split$val)
      test_data_rep  <- outer_split$test
      if (nrow(train_data_rep) < 20L || nrow(test_data_rep) < 5L) {
        log_msg(paste0("  Rep ", rep_id, ": insufficient data (train=",
                        nrow(train_data_rep), ", test=", nrow(test_data_rep),
                        "). Skipping."),
                level = "WARN", log_file = log_file)
        next
      }

      fold_list <- create_kfold_splits(
        data       = train_data_rep,
        n_folds    = n_folds_oof,
        target_var = target_var,
        config     = config,
        seed       = oof_seed
      )

      train_data_reps[[rep_id]] <- train_data_rep
      test_data_reps[[rep_id]]  <- test_data_rep
      fold_lists[[rep_id]]      <- fold_list
    }

    step_a_elapsed <- (proc.time() - step_a_t0)["elapsed"]
    valid_reps <- remaining_reps[!vapply(fold_lists[remaining_reps], is.null,
                                          logical(1))]
    log_msg(paste0("Step A complete: ", length(valid_reps), "/",
                    length(remaining_reps),
                    " reps have valid splits (",
                    format_duration(step_a_elapsed), ")"),
            log_file = log_file)

    # =========================================================================
    # STEP B: Flat fold dispatch (mclapply, batched, checkpointed)
    # =========================================================================
    # Build flat list of (rep_id, fold_k) tasks
    fold_task_list  <- list()
    fold_task_index <- vector("list", n_reps)  # rep_id -> positions in task list

    for (rep_id in valid_reps) {
      n_folds_rep <- length(fold_lists[[rep_id]])
      for (k in seq_len(n_folds_rep)) {
        pos <- length(fold_task_list) + 1L
        fold_task_list[[pos]] <- list(rep_id = rep_id, fold_k = k)
        fold_task_index[[rep_id]] <- c(fold_task_index[[rep_id]], pos)
      }
    }

    n_total_tasks <- length(fold_task_list)

    # Determine which tasks are already completed (from fold checkpoint)
    completed_tasks <- integer(0)
    fold_results <- vector("list", n_total_tasks)
    if (!is.null(fold_checkpoint)) {
      # Validate that the fold checkpoint matches the current task list
      cp_matches <- (length(fold_checkpoint$fold_task_list) == n_total_tasks)
      if (cp_matches) {
        for (ti in seq_len(n_total_tasks)) {
          if (!identical(fold_checkpoint$fold_task_list[[ti]]$rep_id,
                         fold_task_list[[ti]]$rep_id) ||
              !identical(fold_checkpoint$fold_task_list[[ti]]$fold_k,
                         fold_task_list[[ti]]$fold_k)) {
            cp_matches <- FALSE
            break
          }
        }
      }
      if (cp_matches && !is.null(fold_checkpoint$fold_results)) {
        fold_results <- fold_checkpoint$fold_results
        completed_tasks <- fold_checkpoint$completed
        log_msg(paste0("Fold checkpoint validated: ", length(completed_tasks),
                        "/", n_total_tasks, " tasks already done."),
                log_file = log_file)
      } else {
        log_msg("Fold checkpoint does not match current task list. Starting fresh.",
                level = "WARN", log_file = log_file)
        fold_checkpoint <- NULL
      }
    }

    remaining_task_idx <- setdiff(seq_len(n_total_tasks), completed_tasks)

    log_msg(paste0("Step B: Dispatching ", length(remaining_task_idx), "/",
                    n_total_tasks, " fold tasks across ",
                    length(valid_reps), " reps x ", n_folds_oof, " folds"),
            log_file = log_file)

    # Closure: process a single fold task by index
    process_fold <- function(task_idx) {
      task    <- fold_task_list[[task_idx]]
      rep_id  <- task$rep_id
      fold_k  <- task$fold_k
      trep    <- train_data_reps[[rep_id]]
      finfo   <- fold_lists[[rep_id]][[fold_k]]

      safe_tryCatch(
        process_oof_fold_task(
          train_data_rep = trep,
          fold_info      = finfo,
          fold_k         = fold_k,
          feature_cols   = feature_cols,
          target_col     = target_var,
          model_names    = model_names,
          config         = config,
          oof_seed       = oof_seed
        ),
        context = paste0("Rep ", rep_id, " fold ", fold_k)
      )
    }

    # Dispatch in batches of n_cores with checkpointing
    n_cores <- max(1L, min(n_cores, length(remaining_task_idx)))
    batch_size <- n_cores
    if (length(remaining_task_idx) > 0L) {
      n_batches <- ceiling(length(remaining_task_idx) / batch_size)

      if (n_cores > 1L) {
        log_msg(paste0("  Parallelizing ", length(remaining_task_idx),
                        " fold tasks across ", n_cores, " cores (",
                        n_batches, " batches)"),
                log_file = log_file)
      }

      step_b_t0 <- proc.time()

      for (batch_idx in seq_len(n_batches)) {
        batch_start <- (batch_idx - 1L) * batch_size + 1L
        batch_end   <- min(batch_idx * batch_size, length(remaining_task_idx))
        batch_tasks <- remaining_task_idx[batch_start:batch_end]

        log_msg(paste0("  Fold batch ", batch_idx, "/", n_batches,
                        " (", length(batch_tasks), " tasks)"),
                log_file = log_file)

        batch_t0 <- proc.time()

        if (n_cores > 1L) {
          batch_results <- parallel::mclapply(
            batch_tasks, process_fold, mc.cores = n_cores
          )
        } else {
          batch_results <- lapply(batch_tasks, process_fold)
        }

        # Store results
        for (i in seq_along(batch_tasks)) {
          fold_results[[batch_tasks[i]]] <- batch_results[[i]]
        }
        completed_tasks <- c(completed_tasks, batch_tasks)

        # Checkpoint fold results after each batch
        if (!is.null(fold_cp_path)) {
          tryCatch(
            saveRDS(list(stage           = "folds",
                         fold_results    = fold_results,
                         completed       = completed_tasks,
                         fold_task_list  = fold_task_list),
                    fold_cp_path),
            error = function(e) {
              log_msg(paste0("WARNING: fold checkpoint save failed: ",
                              conditionMessage(e)),
                      level = "WARN", log_file = log_file)
            }
          )
        }

        # Log batch summary
        batch_elapsed <- (proc.time() - batch_t0)["elapsed"]
        n_ok <- sum(!vapply(batch_results, is.null, logical(1)))
        log_msg(paste0("  Fold batch ", batch_idx, " complete: ", n_ok, "/",
                        length(batch_tasks), " tasks succeeded (",
                        format_duration(batch_elapsed), ")"),
                log_file = log_file)

        gc(verbose = FALSE)
      }

      step_b_elapsed <- (proc.time() - step_b_t0)["elapsed"]
      log_msg(paste0("Step B complete: all fold tasks dispatched (",
                      format_duration(step_b_elapsed), ")"),
              log_file = log_file)
    } else {
      log_msg("Step B: all fold tasks already completed (from checkpoint).",
              log_file = log_file)
    }

    # =========================================================================
    # STEP C: Assemble and evaluate (sequential)
    # =========================================================================
    log_msg("Step C: Assembling OOF matrices and training meta-learners ...",
            log_file = log_file)
    step_c_t0 <- proc.time()

    for (rep_id in valid_reps) {
      rep_t0 <- proc.time()
      seed <- get_rep_seed(rep_id, config)

      train_data_rep <- train_data_reps[[rep_id]]
      test_data_rep  <- test_data_reps[[rep_id]]
      n_train_rep    <- nrow(train_data_rep)

      # --- Gather fold results for this rep ---
      task_positions <- fold_task_index[[rep_id]]

      # Initialize OOF matrix and tracking structures
      oof_matrix <- matrix(NA_real_,
                           nrow = n_train_rep,
                           ncol = length(model_names),
                           dimnames = list(NULL, model_names))
      model_fold_successes <- setNames(integer(length(model_names)), model_names)
      fold_failures <- data.frame(model = character(0), fold = integer(0),
                                  error_message = character(0),
                                  stringsAsFactors = FALSE)

      all_folds_failed <- TRUE
      for (ti in task_positions) {
        fr <- fold_results[[ti]]
        if (is.null(fr)) {
          # Entire fold task failed
          for (m in model_names) {
            fold_failures <- rbind(fold_failures, data.frame(
              model = m, fold = fold_task_list[[ti]]$fold_k,
              error_message = "Fold task returned NULL",
              stringsAsFactors = FALSE))
          }
          next
        }
        all_folds_failed <- FALSE
        val_idx <- fr$val_idx

        # Store model predictions in OOF matrix
        for (m in names(fr$model_predictions)) {
          oof_matrix[val_idx, m] <- fr$model_predictions[[m]]
          model_fold_successes[m] <- model_fold_successes[m] + fr$model_successes[m]
        }

        # Collect fold-level failures
        if (nrow(fr$failures) > 0L) {
          fold_failures <- rbind(fold_failures, fr$failures)
        }
      }

      # Skip rep if all folds failed
      if (all_folds_failed) {
        log_msg(paste0("  Rep ", rep_id,
                        ": all fold tasks failed. Skipping."),
                level = "WARN", log_file = log_file)
        next
      }

      # --- Determine valid/failed models ---
      failed_models <- model_names[model_fold_successes == 0L]
      valid_models  <- model_names[model_fold_successes > 0L]

      if (length(failed_models) > 0L) {
        log_msg(paste0("  Rep ", rep_id, ": ", length(failed_models),
                        " model(s) failed in ALL folds, excluded: ",
                        paste(toupper(failed_models), collapse = ", ")),
                level = "WARN", log_file = log_file)
        oof_matrix <- oof_matrix[, valid_models, drop = FALSE]
      }

      if (ncol(oof_matrix) < 2L) {
        log_msg(paste0("  Rep ", rep_id,
                        ": fewer than 2 valid models. Skipping."),
                level = "WARN", log_file = log_file)
        next
      }

      actual_values <- train_data_rep[[target_var]]

      # --- Train meta-learners on the OOF matrix ---
      meta_results <- setNames(vector("list", length(meta_learner_types)),
                               meta_learner_types)
      for (mt in meta_learner_types) {
        meta_results[[mt]] <- safe_tryCatch(
          train_meta_learner(
            oof_matrix    = oof_matrix,
            actual_values = actual_values,
            meta_type     = mt,
            config        = config,
            log_file      = NULL
          ),
          context = paste0("Stacking rep ", rep_id, " meta-learner ", toupper(mt))
        )
      }

      # --- Evaluate stacked ensembles on the test set ---
      eval_results <- setNames(vector("list", length(meta_learner_types)),
                               meta_learner_types)
      for (mt in meta_learner_types) {
        if (is.null(meta_results[[mt]])) next
        eval_results[[mt]] <- safe_tryCatch(
          evaluate_stacked_ensemble(
            train_data        = train_data_rep,
            test_data         = test_data_rep,
            feature_cols      = feature_cols,
            target_col        = target_var,
            meta_model_result = meta_results[[mt]],
            config            = config,
            log_file          = NULL
          ),
          context = paste0("Stacking rep ", rep_id, " eval ", toupper(mt))
        )
      }

      # --- Package rep result ---
      rep_result <- list(
        rep                = rep_id,
        seed               = seed,
        n_train            = nrow(train_data_rep),
        n_test             = nrow(test_data_rep),
        oof_model_names    = valid_models,
        oof_failed_models  = failed_models,
        oof_fold_failures  = fold_failures,
        meta_results       = meta_results,
        eval_results       = eval_results
      )

      for (mt in meta_learner_types) {
        if (!is.null(eval_results[[mt]])) {
          rep_result[[paste0("stacked_", mt, "_R2")]] <-
            eval_results[[mt]]$stacked_metrics$R2
          rep_result[[paste0("stacked_", mt, "_RMSE")]] <-
            eval_results[[mt]]$stacked_metrics$RMSE
        }
      }

      best_indiv_R2 <- -Inf
      best_indiv_name <- NA_character_
      for (mt in meta_learner_types) {
        if (!is.null(eval_results[[mt]])) {
          for (bm in names(eval_results[[mt]]$base_model_metrics)) {
            bm_metrics <- eval_results[[mt]]$base_model_metrics[[bm]]
            if (!is.null(bm_metrics) && !is.na(bm_metrics$R2) &&
                bm_metrics$R2 > best_indiv_R2) {
              best_indiv_R2 <- bm_metrics$R2
              best_indiv_name <- bm
            }
          }
          break
        }
      }
      rep_result$best_individual_R2   <- best_indiv_R2
      rep_result$best_individual_name <- best_indiv_name
      rep_result$best_individual_RMSE <- NA_real_
      for (mt in meta_learner_types) {
        if (!is.null(eval_results[[mt]]) && !is.na(best_indiv_name)) {
          bm_m <- eval_results[[mt]]$base_model_metrics[[best_indiv_name]]
          if (!is.null(bm_m)) rep_result$best_individual_RMSE <- bm_m$RMSE
          break
        }
      }

      rep_results[[rep_id]] <- rep_result

      rep_elapsed <- (proc.time() - rep_t0)["elapsed"]
      log_msg(paste0("  Rep ", rep_id, " assembled (",
                      format_duration(rep_elapsed), ")"),
              log_file = log_file)
    }

    # Save final rep-level checkpoint
    if (!is.null(cp_path)) {
      tryCatch(
        saveRDS(list(rep_results = rep_results), cp_path),
        error = function(e) {
          log_msg(paste0("WARNING: final checkpoint save failed: ",
                          conditionMessage(e)),
                  level = "WARN", log_file = log_file)
        }
      )
    }

    # Delete fold checkpoint file after successful assembly
    if (!is.null(fold_cp_path) && file.exists(fold_cp_path)) {
      tryCatch(file.remove(fold_cp_path), error = function(e) NULL)
      log_msg("Fold checkpoint removed after successful assembly.",
              log_file = log_file)
    }

    # Free large objects from Step A/B
    rm(train_data_reps, test_data_reps, fold_lists, fold_results,
       fold_task_list, fold_task_index)
    gc(verbose = FALSE)

    step_c_elapsed <- (proc.time() - step_c_t0)["elapsed"]
    log_msg(paste0("Step C complete: all reps assembled (",
                    format_duration(step_c_elapsed), ")"),
            log_file = log_file)

  } else {
    log_msg("All reps already completed (from checkpoint). Skipping to aggregation.",
            log_file = log_file)
  }

  pipeline_elapsed <- (proc.time() - pipeline_start)["elapsed"]
  log_msg(paste0("=== Stacking pipeline complete: ", dataset_name,
                  " | ", format_duration(pipeline_elapsed), " ==="),
          log_file = log_file)

  # ---------------------------------------------------------------------------
  # Collect predictions from rep_results for CSV export
  # ---------------------------------------------------------------------------
  all_predictions <- list()
  for (rep_idx in seq_len(n_reps)) {
    rr <- rep_results[[rep_idx]]
    if (is.null(rr)) next

    for (mt in meta_learner_types) {
      er <- rr$eval_results[[mt]]
      if (is.null(er)) next

      all_predictions[[length(all_predictions) + 1L]] <- data.frame(
        rep       = rr$rep,
        model     = paste0("stacked_", mt),
        Plot_ID   = er$test_plot_ids,
        observed  = er$test_observed,
        predicted = er$stacked_predictions,
        stringsAsFactors = FALSE
      )

      if (mt == meta_learner_types[1L]) {
        for (bm in names(er$base_model_predictions)) {
          bm_preds <- er$base_model_predictions[[bm]]
          if (!is.null(bm_preds)) {
            all_predictions[[length(all_predictions) + 1L]] <- data.frame(
              rep       = rr$rep,
              model     = bm,
              Plot_ID   = er$test_plot_ids,
              observed  = er$test_observed,
              predicted = bm_preds,
              stringsAsFactors = FALSE
            )
          }
        }
      }
    }
  }

  # ---------------------------------------------------------------------------
  # Aggregate results across repetitions
  # ---------------------------------------------------------------------------
  valid_reps <- rep_results[!vapply(rep_results, is.null, logical(1))]
  n_valid <- length(valid_reps)

  if (n_valid == 0L) {
    log_msg("Stacking pipeline: ALL repetitions failed. No results to aggregate.",
            level = "ERROR", log_file = log_file)
    return(list(
      rep_results             = rep_results,
      summary                 = NULL,
      base_model_contributions = NULL,
      stacking_benefit        = NULL,
      config_snapshot         = config,
      dataset_name            = dataset_name,
      target_var              = target_var,
      n_reps_completed        = 0L,
      total_time_seconds      = as.numeric(pipeline_elapsed)
    ))
  }

  # Build summary comparison table
  summary_rows <- list()
  for (rr in valid_reps) {
    row <- data.frame(
      rep                  = rr$rep,
      best_individual_name = rr$best_individual_name,
      best_individual_R2   = rr$best_individual_R2,
      best_individual_RMSE = rr$best_individual_RMSE,
      stringsAsFactors = FALSE
    )
    for (mt in meta_learner_types) {
      row[[paste0("stacked_", mt, "_R2")]] <-
        rr[[paste0("stacked_", mt, "_R2")]]
      row[[paste0("stacked_", mt, "_RMSE")]] <-
        rr[[paste0("stacked_", mt, "_RMSE")]]
    }
    summary_rows <- c(summary_rows, list(row))
  }
  summary_df <- do.call(rbind, summary_rows)
  rownames(summary_df) <- NULL

  # Compute stacking benefit
  stacking_benefit <- list()
  for (mt in meta_learner_types) {
    r2_col <- paste0("stacked_", mt, "_R2")
    if (r2_col %in% colnames(summary_df)) {
      stacked_r2 <- summary_df[[r2_col]]
      indiv_r2   <- summary_df$best_individual_R2
      valid_both <- !is.na(stacked_r2) & !is.na(indiv_r2)
      if (sum(valid_both) > 0L) {
        delta_r2 <- stacked_r2[valid_both] - indiv_r2[valid_both]
        stacking_benefit[[mt]] <- list(
          mean_delta_R2    = mean(delta_r2),
          median_delta_R2  = median(delta_r2),
          pct_reps_improved = mean(delta_r2 > 0) * 100,
          mean_stacked_R2  = mean(stacked_r2[valid_both]),
          mean_best_indiv_R2 = mean(indiv_r2[valid_both])
        )

        log_msg(paste0("[SUMMARY] Stacking (", toupper(mt),
                        "): mean delta-R2 = ",
                        sprintf("%.4f", stacking_benefit[[mt]]$mean_delta_R2),
                        " | improved in ",
                        sprintf("%.1f%%", stacking_benefit[[mt]]$pct_reps_improved),
                        " of reps"),
                log_file = log_file)
      }
    }
  }

  # Collect base model contributions (meta-learner weights/importance)
  base_contributions <- list()
  for (mt in meta_learner_types) {
    imp_list <- list()
    for (rr in valid_reps) {
      if (!is.null(rr$meta_results[[mt]])) {
        imp_list <- c(imp_list, list(rr$meta_results[[mt]]$importance))
      }
    }
    if (length(imp_list) > 0L) {
      # Average importance across reps
      all_names <- unique(unlist(lapply(imp_list, names)))
      imp_matrix <- matrix(0, nrow = length(all_names), ncol = length(imp_list),
                          dimnames = list(all_names, NULL))
      for (i in seq_along(imp_list)) {
        for (nm in names(imp_list[[i]])) {
          imp_matrix[nm, i] <- imp_list[[i]][nm]
        }
      }
      base_contributions[[mt]] <- data.frame(
        base_model       = all_names,
        mean_importance  = rowMeans(imp_matrix, na.rm = TRUE),
        sd_importance    = apply(imp_matrix, 1, sd, na.rm = TRUE),
        stringsAsFactors = FALSE
      )
      base_contributions[[mt]] <- base_contributions[[mt]][
        order(base_contributions[[mt]]$mean_importance, decreasing = TRUE), ]
      rownames(base_contributions[[mt]]) <- NULL
    }
  }

  # ---------------------------------------------------------------------------
  # Return
  # ---------------------------------------------------------------------------
  # Combine all predictions into a single data.frame
  predictions_df <- if (length(all_predictions) > 0L) {
    do.call(rbind, all_predictions)
  } else {
    data.frame(rep = integer(0), model = character(0), Plot_ID = character(0),
               observed = numeric(0), predicted = numeric(0),
               stringsAsFactors = FALSE)
  }
  rownames(predictions_df) <- NULL

  list(
    rep_results              = rep_results,
    summary                  = summary_df,
    all_predictions          = predictions_df,
    base_model_contributions = base_contributions,
    stacking_benefit         = stacking_benefit,
    config_snapshot          = config,
    dataset_name             = dataset_name,
    target_var               = target_var,
    platform                 = platform,
    n_reps_completed         = n_valid,
    total_time_seconds       = as.numeric(pipeline_elapsed)
  )
}


# =============================================================================
# save_results()
# =============================================================================
#' Save the results of the stacking pipeline to RDS and CSV files
#'
#' @param results     List.  Output of run_meta_modeling_pipeline().
#' @param output_dir  Character.  Directory to write outputs to.
#' @param dataset_name Character.  Used for file naming.
#' @param target_var  Character.  Target variable name.
#' @return Invisible list of output file paths.

save_results <- function(results, output_dir, dataset_name,
                                 target_var) {

  ensure_dir(output_dir)
  prefix <- paste0(dataset_name, "_", target_var)
  prefix <- gsub("[^A-Za-z0-9_.-]", "_", prefix)

  output_files <- list()

  # --- 1. Full RDS ---
  rds_path <- file.path(output_dir, paste0(prefix, "_results.rds"))
  tryCatch({
    saveRDS(results, file = rds_path)
    log_msg(paste0("Saved stacking results RDS: ", rds_path))
    output_files$rds <- rds_path
  }, error = function(e) {
    log_msg(paste0("Failed to save stacking results RDS: ", conditionMessage(e)),
            level = "ERROR")
  })

  # --- 2. Summary comparison CSV ---
  if (!is.null(results$summary)) {
    csv_path <- file.path(output_dir,
                          paste0(prefix, "_summary.csv"))
    tryCatch({
      summary_df <- results$summary
      summary_df$dataset <- dataset_name
      summary_df$target  <- target_var
      utils::write.csv(summary_df, file = csv_path, row.names = FALSE)
      log_msg(paste0("Saved stacking summary CSV: ", csv_path))
      output_files$summary_csv <- csv_path
    }, error = function(e) {
      log_msg(paste0("Failed to save summary CSV: ", conditionMessage(e)),
              level = "ERROR")
    })
  }

  # --- 3. Predictions CSV (per-rep, per-model, per-plot) ---
  if (!is.null(results$all_predictions) && nrow(results$all_predictions) > 0L) {
    csv_preds_path <- file.path(output_dir,
                                paste0(prefix, "_predictions.csv"))
    tryCatch({
      preds_df <- results$all_predictions
      preds_df$dataset <- dataset_name
      preds_df$target  <- target_var
      utils::write.csv(preds_df, file = csv_preds_path, row.names = FALSE)
      log_msg(paste0("Saved stacking predictions CSV (",
                      nrow(preds_df), " rows): ", csv_preds_path))
      output_files$predictions_csv <- csv_preds_path
    }, error = function(e) {
      log_msg(paste0("Failed to save predictions CSV: ", conditionMessage(e)),
              level = "ERROR")
    })
  }

  # --- 4. Base model contributions CSV ---
  if (!is.null(results$base_model_contributions)) {
    for (mt in names(results$base_model_contributions)) {
      csv_path <- file.path(output_dir,
                            paste0(prefix, "_contributions_", mt, ".csv"))
      tryCatch({
        contrib_df <- results$base_model_contributions[[mt]]
        contrib_df$meta_learner <- mt
        contrib_df$dataset      <- dataset_name
        contrib_df$target       <- target_var
        utils::write.csv(contrib_df, file = csv_path, row.names = FALSE)
        log_msg(paste0("Saved contributions CSV: ", csv_path))
        output_files[[paste0("contributions_", mt)]] <- csv_path
      }, error = function(e) {
        log_msg(paste0("Failed to save contributions CSV: ",
                        conditionMessage(e)),
                level = "ERROR")
      })
    }
  }

  # --- 5. Per-meta-learner RDS files -------------------------
  # One RDS file is written per meta-learner type, each containing per_rep_metrics, meta_learner, and
  # model_type fields.  We extract these from rep_results.
  if (!is.null(results$rep_results)) {
    # Determine available meta-learner types from the first valid rep
    mt_types <- character(0)
    for (rr in results$rep_results) {
      if (is.null(rr)) next
      mt_types <- grep("^stacked_.*_R2$", names(rr), value = TRUE)
      mt_types <- sub("^stacked_", "", sub("_R2$", "", mt_types))
      if (length(mt_types) > 0L) break
    }

    for (mt in mt_types) {
      r2_field   <- paste0("stacked_", mt, "_R2")
      rmse_field <- paste0("stacked_", mt, "_RMSE")

      per_rep_list <- lapply(results$rep_results, function(rr) {
        if (is.null(rr)) return(NULL)
        list(R2   = rr[[r2_field]]   %||% NA_real_,
             RMSE = rr[[rmse_field]] %||% NA_real_)
      })
      # Remove NULLs
      per_rep_list <- per_rep_list[!vapply(per_rep_list, is.null, logical(1L))]

      ml_rds <- file.path(output_dir,
                           paste0(prefix, "_stacking_", mt, ".rds"))
      tryCatch({
        saveRDS(list(
          dataset_name    = dataset_name,
          target_var      = target_var,
          meta_learner    = mt,
          model_type      = "stacked",
          per_rep_metrics = per_rep_list
        ), file = ml_rds)
        log_msg(paste0("Saved per-meta-learner RDS: ", ml_rds))
        output_files[[paste0("ml_rds_", mt)]] <- ml_rds
      }, error = function(e) {
        log_msg(paste0("Failed to save meta-learner RDS: ",
                        conditionMessage(e)), level = "ERROR")
      })
    }

    # Also save a "best_individual" entry (best single base model per rep)
    per_rep_indiv <- lapply(results$rep_results, function(rr) {
      if (is.null(rr)) return(NULL)
      list(R2   = rr$best_individual_R2   %||% NA_real_,
           RMSE = rr$best_individual_RMSE %||% NA_real_)
    })
    per_rep_indiv <- per_rep_indiv[!vapply(per_rep_indiv, is.null, logical(1L))]

    indiv_rds <- file.path(output_dir,
                            paste0(prefix, "_best_individual.rds"))
    tryCatch({
      saveRDS(list(
        dataset_name    = dataset_name,
        target_var      = target_var,
        meta_learner    = "none",
        model_type      = "best_individual",
        per_rep_metrics = per_rep_indiv
      ), file = indiv_rds)
      log_msg(paste0("Saved best-individual RDS: ", indiv_rds))
      output_files$best_individual_rds <- indiv_rds
    }, error = function(e) {
      log_msg(paste0("Failed to save best-individual RDS: ",
                      conditionMessage(e)), level = "ERROR")
    })
  }

  log_msg(paste0("Stacking results saved: ", length(output_files),
                  " files to ", output_dir))

  invisible(output_files)
}


###############################################################################
# END OF 05_shared_functions.R
###############################################################################
