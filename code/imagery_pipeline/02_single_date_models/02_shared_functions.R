###############################################################################
#                                                                             #
#   02_shared_functions.R                                                     #
#   Soybean Remote Sensing Pipeline -- Single-date and sampling-date models   #
#                                                                             #
#   Shared functions of the single-date (02) and sampling-date (03) models,   #
#   also used by steps 06 and 08: data preparation (one timepoint, or         #
#   summary statistics across timepoints), the modeling loop over models      #
#   and repetitions, and saving of the results.                               #
#                                                                             #
#   Functions:                                                                #
#     prepare_timepoint_data()    -- filter to single timepoint               #
#     prepare_temporal_aggregation() -- compute summary stats across TPs      #
#     run_modeling_pipeline()     -- modeling loop (models x repetitions)     #
#     save_model_results()      -- write RDS + CSV outputs                    #
#                                                                             #
#   Dependencies (must be sourced before this file):                          #
#     config/config.R                                                         #
#     R/utils_common.R                                                        #
#     R/utils_data.R                                                          #
#     R/utils_splitting.R                                                     #
#     R/utils_preprocessing.R                                                 #
#     R/utils_models.R                                                        #
#     R/utils_metrics.R                                                       #
#     R/utils_importance.R                                                    #
#                                                                             #
#   Author:  Bishal G. Tamang                                                 #
#                                                                             #
###############################################################################


# =============================================================================
# prepare_timepoint_data()
# =============================================================================
#' Filter data to a single timepoint and prepare for modeling
#'
#' Subsets the harmonized data to rows matching a single timepoint value,
#' identifies feature columns, and removes rows with missing target values.
#'
#' @param data       Data.frame. The full harmonized dataset with all timepoints.
#' @param timepoint_col Character. Name of the column containing timepoint
#'   identifiers (e.g., "Timepoint").
#' @param timepoint_val Character or numeric. The specific timepoint value to
#'   filter to (e.g., "TP03").
#' @param target_var Character. Name of the target variable column
#'   (e.g., "yield", "peak_lai", "LAI_TP03").
#' @param config     List. Pipeline configuration (passed to
#'   identify_feature_cols).
#' @return A list with elements:
#'   \describe{
#'     \item{data}{Data.frame filtered to the specified timepoint with complete
#'       target values.}
#'     \item{feature_cols}{Character vector of feature column names.}
#'     \item{n_plots}{Integer. Number of unique Plot_IDs.}
#'     \item{n_features}{Integer. Number of feature columns.}
#'   }
#' @details Stops with an informative error if no rows remain after filtering
#'   or if no feature columns are identified.

prepare_timepoint_data <- function(data, timepoint_col, timepoint_val,
                                   target_var, config) {

  # --- Input validation -------------------------------------------------------
  if (!is.data.frame(data)) {
    stop("prepare_timepoint_data: 'data' must be a data.frame.", call. = FALSE)
  }
  if (!timepoint_col %in% colnames(data)) {
    stop("prepare_timepoint_data: timepoint column '", timepoint_col,
         "' not found in data.", call. = FALSE)
  }
  if (!target_var %in% colnames(data)) {
    stop("prepare_timepoint_data: target variable '", target_var,
         "' not found in data.", call. = FALSE)
  }

  # --- Filter to the requested timepoint --------------------------------------
  # Use which() to safely handle NA values in timepoint_col (e.g., rows where
  # LAI_TP_Matched is NA because the spectral acquisition didn't align to any
  # LAI measurement date within the 5-day tolerance window).
  data_tp <- data[which(data[[timepoint_col]] == timepoint_val), , drop = FALSE]

  if (nrow(data_tp) == 0L) {
    stop("prepare_timepoint_data: no rows match ", timepoint_col, " == '",
         timepoint_val, "'.", call. = FALSE)
  }

  log_msg(paste0("Filtered to ", timepoint_col, " == '", timepoint_val,
                  "': ", nrow(data_tp), " rows."))

  # --- Dedup: keep only the closest observation per plot ----------------------
  # When multiple spectral acquisitions align to the same LAI timepoint (e.g.,
  # 5 UAV flights within ±5 DAP of LAI_TP01), keep only the one with the
  # smallest DAP_Difference for each Plot_ID.
  if ("DAP_Difference" %in% colnames(data_tp) &&
      "Plot_ID" %in% colnames(data_tp)) {
    n_before <- nrow(data_tp)
    data_tp$DAP_Difference <- as.numeric(data_tp$DAP_Difference)
    data_tp <- data_tp[order(data_tp$Plot_ID,
                              abs(data_tp$DAP_Difference),
                              na.last = TRUE), ]
    data_tp <- data_tp[!duplicated(data_tp$Plot_ID), , drop = FALSE]
    n_after <- nrow(data_tp)
    if (n_before > n_after) {
      log_msg(paste0("Dedup to closest observation per plot: ",
                      n_before, " -> ", n_after, " rows ",
                      "(removed ", n_before - n_after, " duplicates)."))
    }
  }

  # --- Identify feature columns -----------------------------------------------
  feature_cols <- identify_feature_cols(data_tp, config)

  if (length(feature_cols) == 0L) {
    stop("prepare_timepoint_data: no feature columns identified for ",
         timepoint_col, " == '", timepoint_val, "'.", call. = FALSE)
  }

  # --- Remove rows with NA in target variable ---------------------------------
  na_target <- is.na(data_tp[[target_var]])
  n_removed <- sum(na_target)

  if (n_removed > 0L) {
    log_msg(paste0("Removed ", n_removed, " rows with NA in '", target_var,
                    "'."))
    data_tp <- data_tp[!na_target, , drop = FALSE]
  }

  if (nrow(data_tp) == 0L) {
    stop("prepare_timepoint_data: no rows remain after removing NA target values.",
         call. = FALSE)
  }

  # --- Summary ----------------------------------------------------------------
  n_plots    <- length(unique(data_tp$Plot_ID))
  n_features <- length(feature_cols)

  log_msg(paste0("Timepoint data ready: ", nrow(data_tp), " rows, ",
                  n_plots, " plots, ", n_features, " features."))

  list(
    data         = data_tp,
    feature_cols = feature_cols,
    n_plots      = n_plots,
    n_features   = n_features
  )
}


# =============================================================================
# prepare_temporal_aggregation()
# =============================================================================
#' Aggregate spectral features across timepoints per plot
#'
#' Groups data by Plot_ID and computes summary statistics (mean, max, min, sd,
#' cv) for each numeric feature column across all timepoints.  Retains the
#' target variable (constant within plot) and metadata columns.
#'
#' NO imputation is performed here.  Imputation happens inside the
#' train/val/test split loop to prevent data leakage.
#'
#' @param data         Data.frame. The full harmonized dataset.
#' @param target_var   Character. Name of the target variable.
#' @param config       List. Pipeline configuration.
#' @param growth_stage Character or NULL. If not NULL, filter to rows where the
#'   Growth_Stage column matches this value before aggregating (e.g.,
#'   "Vegetative", "Reproductive", "Maturity").
#' @return A data.frame with one row per Plot_ID and columns:
#'   Plot_ID, metadata columns, target variable, and aggregated feature columns
#'   (suffixed with _mean, _max, _min, _sd, _cv).
#' @details Inf and NaN values are replaced with NA.  Aggregation handles
#'   columns that are entirely NA gracefully (they will be NA in the output).

prepare_temporal_aggregation <- function(data, target_var, config,
                                         growth_stage = NULL) {

  # --- Input validation -------------------------------------------------------
  if (!is.data.frame(data)) {
    stop("prepare_temporal_aggregation: 'data' must be a data.frame.",
         call. = FALSE)
  }
  if (!target_var %in% colnames(data)) {
    stop("prepare_temporal_aggregation: target variable '", target_var,
         "' not found in data.", call. = FALSE)
  }
  if (!"Plot_ID" %in% colnames(data)) {
    stop("prepare_temporal_aggregation: 'Plot_ID' column required.",
         call. = FALSE)
  }

  # --- Optional growth-stage filter -------------------------------------------
  if (!is.null(growth_stage)) {
    if (!"Growth_Stage" %in% colnames(data)) {
      stop("prepare_temporal_aggregation: 'Growth_Stage' column required ",
           "when growth_stage is specified.", call. = FALSE)
    }
    data <- data[data$Growth_Stage == growth_stage, , drop = FALSE]
    log_msg(paste0("Filtered to Growth_Stage == '", growth_stage,
                    "': ", nrow(data), " rows."))
    if (nrow(data) == 0L) {
      stop("prepare_temporal_aggregation: no rows remain after growth stage filter.",
           call. = FALSE)
    }
  }

  # --- Identify feature columns -----------------------------------------------
  feature_cols <- identify_feature_cols(data, config)

  # Keep only numeric feature columns
  numeric_mask <- vapply(data[, feature_cols, drop = FALSE], is.numeric,
                         logical(1))
  feature_cols <- feature_cols[numeric_mask]

  if (length(feature_cols) == 0L) {
    stop("prepare_temporal_aggregation: no numeric feature columns found.",
         call. = FALSE)
  }

  log_msg(paste0("Aggregating ", length(feature_cols),
                  " features across timepoints."))

  # --- Metadata columns to preserve (first value per plot) --------------------
  meta_keep <- c("BC3_ID", "Ortho_ID", "Loc_ID", "Spacing", "Leaf_type", "Location", "Line")
  meta_keep <- intersect(meta_keep, colnames(data))

  # --- Group by Plot_ID and aggregate -----------------------------------------
  plots <- unique(data$Plot_ID)
  n_plots <- length(plots)

  # Suffixes for aggregated features
  agg_suffixes <- c("_mean", "_max", "_min", "_sd", "_cv")
  agg_col_names <- as.vector(outer(feature_cols, agg_suffixes, paste0))

  # Pre-allocate result matrix
  agg_matrix <- matrix(NA_real_, nrow = n_plots, ncol = length(agg_col_names))
  colnames(agg_matrix) <- agg_col_names

  # Pre-allocate metadata
  meta_df <- data.frame(
    Plot_ID = plots,
    stringsAsFactors = FALSE
  )
  for (mc in meta_keep) {
    meta_df[[mc]] <- character(n_plots)
  }
  meta_df[[target_var]] <- numeric(n_plots)

  for (i in seq_len(n_plots)) {
    idx <- which(data$Plot_ID == plots[i])
    plot_data <- data[idx, , drop = FALSE]

    # Metadata: take first value
    for (mc in meta_keep) {
      meta_df[[mc]][i] <- as.character(plot_data[[mc]][1L])
    }
    # Target: take first value (should be constant within plot)
    meta_df[[target_var]][i] <- plot_data[[target_var]][1L]

    # Aggregate each feature
    for (j in seq_along(feature_cols)) {
      fc <- feature_cols[j]
      vals <- plot_data[[fc]]
      vals_clean <- vals[!is.na(vals)]

      base_idx <- (j - 1L) * 5L

      if (length(vals_clean) == 0L) {
        # All NA -- leave as NA
        next
      }

      m  <- mean(vals_clean)
      mx <- max(vals_clean)
      mn <- min(vals_clean)
      s  <- if (length(vals_clean) > 1L) sd(vals_clean) else NA_real_
      # CV = sd / |mean|, handle zero-mean and NA sd cases
      cv <- if (!is.na(s) && abs(m) > .Machine$double.eps) s / abs(m) else NA_real_

      agg_matrix[i, base_idx + 1L] <- m
      agg_matrix[i, base_idx + 2L] <- mx
      agg_matrix[i, base_idx + 3L] <- mn
      agg_matrix[i, base_idx + 4L] <- s
      agg_matrix[i, base_idx + 5L] <- cv
    }
  }

  # --- Combine metadata and aggregated features -------------------------------
  result <- cbind(meta_df, as.data.frame(agg_matrix, stringsAsFactors = FALSE))

  # --- Replace Inf/NaN with NA -----------------
  for (col in colnames(result)) {
    if (is.numeric(result[[col]])) {
      bad <- !is.finite(result[[col]]) & !is.na(result[[col]])
      if (any(bad)) {
        result[[col]][bad] <- NA
      }
    }
  }

  # --- Remove rows with NA target ---------------------------------------------
  na_target <- is.na(result[[target_var]])
  if (any(na_target)) {
    log_msg(paste0("Removed ", sum(na_target),
                    " plots with NA target after aggregation."))
    result <- result[!na_target, , drop = FALSE]
  }

  n_agg_features <- length(agg_col_names)
  log_msg(paste0("Temporal aggregation complete: ", nrow(result), " plots, ",
                  n_agg_features, " aggregated features."))

  result
}


# =============================================================================
# run_modeling_pipeline()
# =============================================================================
#' Modeling pipeline: train the models across N repeated splits
#'
#' Used by the single-date (02) and sampling-date (03) models.  For each
#' repetition, it creates a plot-aware stratified split, preprocesses features
#' (imputation + NZV removal inside the split to prevent leakage), trains each
#' model of config$models$model_names (all seven when NULL), evaluates on the
#' held-out test set, and collects metrics, predictions, and hyperparameter
#' tuning information.
#'
#' Individual model failures within a repetition are logged and
#' skipped rather than aborting the entire pipeline.
#'
#' @param data          Data.frame. The dataset to model (already filtered to
#'   the appropriate timepoint or aggregated).
#' @param dataset_name  Character. Descriptive name for this dataset
#'   (e.g., "SF_UAV_TP03" or "EF_SATELLITE_aggregated").
#' @param target_var    Character. Name of the target variable column.
#' @param target_info   List with metadata about the target:
#'   $label (display name), $type ("yield" or "lai").
#' @param config        List. Full pipeline configuration.
#' @param log_file      Character or NULL. Path to a log file.
#' @return A list with elements:
#'   \describe{
#'     \item{model_results}{Named list: for each model, the output of
#'       aggregate_metrics_across_reps().}
#'     \item{all_predictions}{List of data.frames: per-rep per-model test-set
#'       predictions.}
#'     \item{hyperparameter_summary}{List: per-model best hyperparameter
#'       selections across reps.}
#'     \item{split_tracking}{Data.frame tracking which plots went to which
#'       split in each rep.}
#'     \item{config_snapshot}{The config list at time of run.}
#'   }

run_modeling_pipeline <- function(data, dataset_name, target_var,
                                  target_info, config, log_file = NULL) {

  # --- Input validation -------------------------------------------------------
  if (!is.data.frame(data)) {
    stop("run_modeling_pipeline: 'data' must be a data.frame.", call. = FALSE)
  }
  if (!target_var %in% colnames(data)) {
    stop("run_modeling_pipeline: target '", target_var, "' not in data.",
         call. = FALSE)
  }
  required_cols <- c("Plot_ID", "Spacing", "Leaf_type")
  missing_cols <- setdiff(required_cols, colnames(data))
  if (length(missing_cols) > 0L) {
    stop("run_modeling_pipeline: missing required columns: ",
         paste(missing_cols, collapse = ", "), call. = FALSE)
  }

  # --- Exclude donor-parent checks (713A, 745) --------------------------------
  data <- filter_donor_checks(data, config)

  n_reps <- config$splitting$n_reps
  if (is.null(n_reps) || n_reps < 1L) n_reps <- 50L

  checkpoint_interval <- config$reproducibility$checkpoint_interval
  if (is.null(checkpoint_interval)) checkpoint_interval <- 5L

  model_names <- config$models$model_names %||%
    c("lasso", "ridge", "lm", "pls", "rf", "xgboost", "svm")

  cv_folds_cfg <- config$tuning$cv_folds
  tuning_mode <- if (!is.null(cv_folds_cfg) && cv_folds_cfg > 0L)
    paste0(cv_folds_cfg, "-fold CV") else "validation set"

  log_msg(paste0("=== Starting modeling pipeline: ", dataset_name,
                  " | target: ", target_var,
                  " | n_reps: ", n_reps,
                  " | tuning: ", tuning_mode,
                  " | models: ", paste(model_names, collapse = ","),
                  " | n_obs: ", nrow(data),
                  " | n_plots: ", length(unique(data$Plot_ID)), " ==="),
          log_file = log_file)

  # --- Dynamic LM feature sequence -------------------------------------------
  # Build config$models$lm$n_features_seq at runtime based on available features
  feature_cols_all <- identify_feature_cols(data, config)
  p <- length(feature_cols_all)
  lm_min <- config$models$lm$n_features_min %||% 5L
  lm_max <- config$models$lm$n_features_max %||% 50L
  lm_by  <- config$models$lm$n_features_by  %||% 5L
  config$models$lm$n_features_seq <- seq(
    from = min(lm_min, p),
    to   = min(lm_max, p),
    by   = lm_by
  )
  if (length(config$models$lm$n_features_seq) == 0L) {
    config$models$lm$n_features_seq <- min(p, lm_min)
  }

  # --- Initialize collectors --------------------------------------------------
  # Per-model metric lists: model_name -> list of calc_all_metrics() outputs
  all_metrics <- setNames(
    lapply(model_names, function(m) vector("list", 0L)),
    model_names
  )

  # Per-model prediction data.frames
  all_predictions <- vector("list", 0L)

  # Per-model tuning info
  all_tuning <- setNames(
    lapply(model_names, function(m) vector("list", 0L)),
    model_names
  )

  # Per-model importance vectors
  all_importance <- setNames(
    lapply(model_names, function(m) vector("list", 0L)),
    model_names
  )

  # Per-model selected features lists (for models with explicit selection)
  all_selected_features <- setNames(
    lapply(model_names, function(m) vector("list", 0L)),
    model_names
  )

  # Split tracking
  split_tracking <- data.frame(
    rep        = integer(0),
    Plot_ID    = character(0),
    split      = character(0),
    stringsAsFactors = FALSE
  )

  pipeline_start <- proc.time()

  # ===========================================================================
  # MAIN LOOP: iterate over replications
  # ===========================================================================
  for (rep in seq_len(n_reps)) {

    rep_start <- proc.time()

    log_msg(paste0("--- Rep ", rep, "/", n_reps, " [", dataset_name, "] ---"),
            log_file = log_file)

    # --- (a) Deterministic seed -----------------------------------------------
    seed <- get_rep_seed(rep, config)

    # --- (b) Plot-aware stratified split --------------------------------------
    splits <- tryCatch(
      create_plot_aware_split(data, target_var, config, seed),
      error = function(e) {
        log_msg(paste0("ERROR creating split for rep ", rep, ": ",
                        conditionMessage(e)),
                level = "ERROR", log_file = log_file)
        NULL
      }
    )

    if (is.null(splits)) {
      log_msg(paste0("Skipping rep ", rep, " due to split failure."),
              level = "WARN", log_file = log_file)
      next
    }

    # Check splits are not empty
    # In CV mode, val set is intentionally empty (val_prop = 0)
    cv_mode <- !is.null(config$tuning$cv_folds) && config$tuning$cv_folds > 0L
    val_empty_ok <- cv_mode && nrow(splits$val) == 0L

    if (nrow(splits$train) == 0L || nrow(splits$test) == 0L ||
        (!val_empty_ok && nrow(splits$val) == 0L)) {
      log_msg(paste0("Skipping rep ", rep,
                      ": one or more splits are empty (train=",
                      nrow(splits$train), ", val=", nrow(splits$val),
                      ", test=", nrow(splits$test), ")."),
              level = "WARN", log_file = log_file)
      next
    }

    # --- Track split assignments -----------------------------------------------
    rep_tracking <- rbind(
      data.frame(rep = rep, Plot_ID = splits$train_plots, split = "train",
                 stringsAsFactors = FALSE),
      if (length(splits$val_plots) > 0L)
        data.frame(rep = rep, Plot_ID = splits$val_plots, split = "val",
                   stringsAsFactors = FALSE),
      data.frame(rep = rep, Plot_ID = splits$test_plots,  split = "test",
                 stringsAsFactors = FALSE)
    )
    split_tracking <- rbind(split_tracking, rep_tracking)

    # --- (c) Identify feature columns from training data ----------------------
    feature_cols <- identify_feature_cols(splits$train, config)

    if (length(feature_cols) == 0L) {
      log_msg(paste0("Skipping rep ", rep, ": no feature columns."),
              level = "WARN", log_file = log_file)
      next
    }

    # --- (d) Extract X and y matrices -----------------------------------------
    X_train <- as.matrix(splits$train[, feature_cols, drop = FALSE])
    y_train <- splits$train[[target_var]]

    if (cv_mode) {
      X_val <- NULL
      y_val <- NULL
    } else {
      X_val <- as.matrix(splits$val[, feature_cols, drop = FALSE])
      y_val <- splits$val[[target_var]]
    }

    X_test  <- as.matrix(splits$test[, feature_cols, drop = FALSE])
    y_test  <- splits$test[[target_var]]

    # --- (e) Preprocess: impute missing values (train stats only) -------------
    impute_result <- tryCatch(
      impute_missing_trainonly(X_train, X_val, X_test,
                               method = config$preprocessing$imputation_method %||% "median"),
      error = function(e) {
        log_msg(paste0("Imputation error rep ", rep, ": ", conditionMessage(e)),
                level = "ERROR", log_file = log_file)
        NULL
      }
    )

    if (is.null(impute_result)) {
      log_msg(paste0("Skipping rep ", rep, " due to imputation failure."),
              level = "WARN", log_file = log_file)
      next
    }

    X_train <- impute_result$X_train
    X_val   <- impute_result$X_val
    X_test  <- impute_result$X_test

    # --- (f) Remove near-zero variance features (train stats only) ------------
    nzv_result <- tryCatch(
      remove_nzv_trainonly(
        X_train, X_val, X_test,
        freq_cut   = config$preprocessing$nzv_freq_cut   %||% 95/5,
        unique_cut = config$preprocessing$nzv_unique_cut %||% 10
      ),
      error = function(e) {
        log_msg(paste0("NZV removal error rep ", rep, ": ", conditionMessage(e)),
                level = "ERROR", log_file = log_file)
        NULL
      }
    )

    if (is.null(nzv_result)) {
      log_msg(paste0("Skipping rep ", rep, " due to NZV failure."),
              level = "WARN", log_file = log_file)
      next
    }

    X_train <- nzv_result$X_train
    X_val   <- nzv_result$X_val
    X_test  <- nzv_result$X_test

    # Check we still have features after NZV removal
    if (ncol(X_train) == 0L) {
      log_msg(paste0("Skipping rep ", rep,
                      ": no features remain after NZV removal."),
              level = "WARN", log_file = log_file)
      next
    }

    # Ensure consistent column names
    current_features <- colnames(X_train)

    # --- (f2) Create CV fold IDs (when in CV mode) ----------------------------
    if (cv_mode) {
      cv_seed <- seed + 999L  # deterministic but different from split seed
      fold_info <- create_cv_foldids(y_train,
                                      n_folds = config$tuning$cv_folds,
                                      seed    = cv_seed)
      config$tuning$.foldid   <- fold_info$foldid
      config$tuning$.fold_list <- fold_info$fold_list
    }

    # --- (g) Train each model -------------------------------------------------
    for (model_name in model_names) {

      result <- safe_tryCatch(
        {
          # Train the model (scaling handled inside train_* wrappers for
          # models that need it: lasso, ridge, pls, svm)
          train_fn <- switch(
            model_name,
            lasso   = train_lasso,
            ridge   = train_ridge,
            lm      = train_lm,
            pls     = train_pls,
            rf      = train_rf,
            xgboost = train_xgboost,
            svm     = train_svm
          )

          trained <- train_fn(X_train, y_train, X_val, y_val, config)

          # Predict on test set
          test_preds <- predict_model(trained, X_test, model_name)

          # Compute test metrics
          test_metrics <- calc_all_metrics(y_test, test_preds)

          # Extract feature importance
          imp <- tryCatch(
            get_importance(
              model_name    = model_name,
              trained_result = trained,
              X_train       = X_train,
              y_train       = y_train,
              X_test        = X_test,
              y_test        = y_test,
              feature_names = current_features,
              config        = config
            ),
            error = function(e) {
              log_msg(paste0("Importance extraction failed for ",
                              toupper(model_name), " rep ", rep, ": ",
                              conditionMessage(e)),
                      level = "WARN", log_file = log_file)
              NULL
            }
          )

          # Extract selected features (for models with explicit selection)
          sel_feats <- tryCatch(
            extract_selected_features(model_name, trained, current_features),
            error = function(e) NULL
          )

          list(
            metrics           = test_metrics,
            preds             = test_preds,
            tuning            = trained$best_params,
            importance        = imp,
            selected_features = sel_feats
          )
        },
        context  = paste0(toupper(model_name), " rep ", rep,
                          " [", dataset_name, "]"),
        log_file = log_file
      )

      if (!is.null(result)) {
        # Store metrics
        all_metrics[[model_name]] <- c(
          all_metrics[[model_name]],
          list(result$metrics)
        )

        # Store predictions
        pred_df <- data.frame(
          rep         = rep,
          model       = model_name,
          Plot_ID     = splits$test[["Plot_ID"]],
          observed    = y_test,
          predicted   = result$preds,
          stringsAsFactors = FALSE
        )
        all_predictions <- c(all_predictions, list(pred_df))

        # Store tuning info
        all_tuning[[model_name]] <- c(
          all_tuning[[model_name]],
          list(result$tuning)
        )

        # Store importance
        if (!is.null(result$importance)) {
          all_importance[[model_name]] <- c(
            all_importance[[model_name]],
            list(result$importance)
          )
        }

        # Store selected features (LASSO non-zero coefs, LM VIF-filtered set)
        if (!is.null(result$selected_features)) {
          all_selected_features[[model_name]] <- c(
            all_selected_features[[model_name]],
            list(result$selected_features)
          )
        }

        log_msg(paste0("  ", toupper(model_name),
                        " | R2=", sprintf("%.3f", result$metrics$R2),
                        " RMSE=", sprintf("%.3f", result$metrics$RMSE)),
                log_file = log_file)
      }
      # if result is NULL, the error was already logged by
      # safe_tryCatch; we simply skip this model for this rep.

    }  # end model loop

    # --- (i) Garbage collection every 10 reps ---------------------------------
    if (rep %% 10L == 0L) {
      gc(verbose = FALSE)
      rep_elapsed <- (proc.time() - rep_start)["elapsed"]
      log_msg(paste0("GC after rep ", rep, " (", round(rep_elapsed, 1), "s)."),
              log_file = log_file)
    }

    # --- (j) Checkpoint every N reps ------------------------------------------
    if (rep %% checkpoint_interval == 0L &&
        !is.null(config$reproducibility$save_rds) &&
        isTRUE(config$reproducibility$save_rds)) {

      checkpoint_dir <- file.path(config$paths$outputs_sampling_date, "checkpoints")
      ensure_dir(checkpoint_dir)

      checkpoint_data <- list(
        completed_reps      = rep,
        all_metrics         = all_metrics,
        all_predictions     = all_predictions,
        all_tuning          = all_tuning,
        all_importance      = all_importance,
        all_selected_features = all_selected_features,
        split_tracking      = split_tracking
      )

      save_checkpoint(
        checkpoint_data,
        file.path(checkpoint_dir,
                  paste0(dataset_name, "_", target_var,
                         "_checkpoint_rep", rep, ".rds")),
        label = paste0(dataset_name, " rep ", rep)
      )
    }

  }  # end rep loop

  pipeline_elapsed <- (proc.time() - pipeline_start)["elapsed"]
  log_msg(paste0("=== Pipeline complete: ", dataset_name,
                  " | ", format_duration(pipeline_elapsed), " ==="),
          log_file = log_file)

  # ===========================================================================
  # Aggregate metrics across reps for each model
  # ===========================================================================
  ci_level <- config$ci$confidence_level %||% 0.95

  model_results <- setNames(
    lapply(model_names, function(m) {
      metrics_list <- all_metrics[[m]]
      if (length(metrics_list) < 2L) {
        log_msg(paste0("Model '", toupper(m), "' has <2 successful reps (",
                        length(metrics_list), "). Cannot aggregate."),
                level = "WARN", log_file = log_file)
        return(NULL)
      }
      tryCatch(
        aggregate_metrics_across_reps(metrics_list, ci_level = ci_level),
        error = function(e) {
          log_msg(paste0("Aggregation failed for ", toupper(m), ": ",
                          conditionMessage(e)),
                  level = "ERROR", log_file = log_file)
          NULL
        }
      )
    }),
    model_names
  )

  # --- Aggregate importance across reps ---------------------------------------
  importance_summary <- setNames(
    lapply(model_names, function(m) {
      imp_list <- all_importance[[m]]
      if (length(imp_list) < 2L) return(NULL)
      tryCatch(
        aggregate_importance_across_reps(imp_list, names(imp_list[[1L]])),
        error = function(e) {
          log_msg(paste0("Importance aggregation failed for ", toupper(m), ": ",
                          conditionMessage(e)),
                  level = "WARN", log_file = log_file)
          NULL
        }
      )
    }),
    model_names
  )

  # --- Aggregate feature selection across reps --------------------------------
  feature_selection_summary <- setNames(
    lapply(model_names, function(m) {
      sel_list <- all_selected_features[[m]]
      if (length(sel_list) < 1L) return(NULL)
      tryCatch(
        aggregate_selection_across_reps(sel_list, feature_cols_all),
        error = function(e) {
          log_msg(paste0("Feature selection aggregation failed for ",
                          toupper(m), ": ", conditionMessage(e)),
                  level = "WARN", log_file = log_file)
          NULL
        }
      )
    }),
    model_names
  )

  # --- Combine predictions into single data.frame -----------------------------
  if (length(all_predictions) > 0L) {
    predictions_df <- do.call(rbind, all_predictions)
    rownames(predictions_df) <- NULL
  } else {
    predictions_df <- data.frame(
      rep = integer(0), model = character(0), Plot_ID = character(0),
      observed = numeric(0), predicted = numeric(0),
      stringsAsFactors = FALSE
    )
  }

  # --- Hyperparameter summary -------------------------------------------------
  hyperparameter_summary <- setNames(
    lapply(model_names, function(m) {
      tuning_list <- all_tuning[[m]]
      if (length(tuning_list) == 0L) return(NULL)
      # Convert list of lists to data.frame
      tryCatch({
        params_df <- do.call(rbind, lapply(seq_along(tuning_list), function(i) {
          params <- tuning_list[[i]]
          df_row <- as.data.frame(lapply(params, function(x) x[1L]),
                                  stringsAsFactors = FALSE)
          df_row$rep <- i
          df_row
        }))
        params_df
      }, error = function(e) {
        log_msg(paste0("Hyperparameter summary failed for ", toupper(m), ": ",
                        conditionMessage(e)),
                level = "WARN", log_file = log_file)
        NULL
      })
    }),
    model_names
  )

  # ===========================================================================
  # Build per-model prediction summaries
  # ===========================================================================
  # Restructure predictions into a named list (model -> data.frame) at
  # results$predictions[[model_name]].
  predictions <- setNames(
    lapply(model_names, function(m) {
      sub_df <- predictions_df[predictions_df$model == m, , drop = FALSE]
      if (nrow(sub_df) == 0L) return(NULL)
      # Aggregate across reps: median prediction per Plot_ID
      plot_ids <- unique(sub_df$Plot_ID)
      agg_obs  <- vapply(plot_ids, function(pid) {
        median(sub_df$observed[sub_df$Plot_ID == pid], na.rm = TRUE)
      }, numeric(1L))
      agg_pred <- vapply(plot_ids, function(pid) {
        median(sub_df$predicted[sub_df$Plot_ID == pid], na.rm = TRUE)
      }, numeric(1L))
      data.frame(Plot_ID   = plot_ids,
                 observed  = agg_obs,
                 predicted = agg_pred,
                 stringsAsFactors = FALSE)
    }),
    model_names
  )

  # ===========================================================================
  # Return results
  # ===========================================================================
  list(
    model_results              = model_results,
    per_rep_metrics            = all_metrics,
    predictions                = predictions,
    all_predictions            = predictions_df,
    hyperparameter_summary     = hyperparameter_summary,
    importance_summary         = importance_summary,
    feature_selection_summary  = feature_selection_summary,
    split_tracking             = split_tracking,
    config_snapshot            = config,
    dataset_name               = dataset_name,
    target_var                 = target_var,
    target_info                = target_info,
    n_reps_completed           = n_reps,
    total_time_seconds         = as.numeric(pipeline_elapsed)
  )
}


# =============================================================================
# save_model_results()
# =============================================================================
#' Save the results of run_modeling_pipeline() to RDS and CSV files
#'
#' Writes the full results object as an RDS file and extracts summary tables
#' as CSV files for easier inspection and downstream consumption.
#'
#' @param results     List. Output of run_modeling_pipeline().
#' @param output_dir  Character. Directory to write outputs to.
#' @param dataset_name Character. Used for constructing file names.
#' @param target_info List with $label and $type.
#' @param task_id     Integer or character. SLURM task ID or "local".
#' @return Invisible list of output file paths.

save_model_results <- function(results, output_dir, dataset_name,
                                target_info, task_id = "local") {

  ensure_dir(output_dir)

  # --- File name prefix -------------------------------------------------------
  prefix <- paste0(dataset_name, "_", results$target_var)
  prefix <- gsub("[^A-Za-z0-9_.-]", "_", prefix)  # sanitize

  output_files <- list()

  # --- 1. Full RDS ------------------------------------------------------------
  rds_path <- file.path(output_dir, paste0(prefix, "_results.rds"))
  tryCatch({
    saveRDS(results, file = rds_path)
    log_msg(paste0("Saved RDS: ", rds_path))
    output_files$rds <- rds_path
  }, error = function(e) {
    log_msg(paste0("Failed to save RDS: ", conditionMessage(e)),
            level = "ERROR")
  })

  # --- 2. Model metrics summary CSV ------------------------------------------
  metrics_rows <- list()
  for (m in names(results$model_results)) {
    mr <- results$model_results[[m]]
    if (is.null(mr)) next
    mr$model   <- m
    mr$dataset <- dataset_name
    mr$target  <- results$target_var
    metrics_rows <- c(metrics_rows, list(mr))
  }

  if (length(metrics_rows) > 0L) {
    metrics_df <- do.call(rbind, metrics_rows)
    rownames(metrics_df) <- NULL
    csv_metrics_path <- file.path(output_dir,
                                  paste0(prefix, "_model_metrics_summary.csv"))
    tryCatch({
      utils::write.csv(metrics_df, file = csv_metrics_path, row.names = FALSE)
      log_msg(paste0("Saved metrics CSV: ", csv_metrics_path))
      output_files$metrics_csv <- csv_metrics_path
    }, error = function(e) {
      log_msg(paste0("Failed to save metrics CSV: ", conditionMessage(e)),
              level = "ERROR")
    })
  }

  # --- 3. Predictions CSV -----------------------------------------------------
  if (!is.null(results$all_predictions) && nrow(results$all_predictions) > 0L) {
    csv_preds_path <- file.path(output_dir,
                                paste0(prefix, "_predictions.csv"))
    tryCatch({
      utils::write.csv(results$all_predictions, file = csv_preds_path,
                        row.names = FALSE)
      log_msg(paste0("Saved predictions CSV: ", csv_preds_path))
      output_files$predictions_csv <- csv_preds_path
    }, error = function(e) {
      log_msg(paste0("Failed to save predictions CSV: ", conditionMessage(e)),
              level = "ERROR")
    })
  }

  # --- 4. Split tracking CSV --------------------------------------------------
  if (!is.null(results$split_tracking) && nrow(results$split_tracking) > 0L) {
    csv_splits_path <- file.path(output_dir,
                                 paste0(prefix, "_split_tracking.csv"))
    tryCatch({
      utils::write.csv(results$split_tracking, file = csv_splits_path,
                        row.names = FALSE)
      log_msg(paste0("Saved split tracking CSV: ", csv_splits_path))
      output_files$splits_csv <- csv_splits_path
    }, error = function(e) {
      log_msg(paste0("Failed to save split tracking CSV: ", conditionMessage(e)),
              level = "ERROR")
    })
  }

  # --- 5. Hyperparameter summary CSV ------------------------------------------
  hp_rows <- list()
  for (m in names(results$hyperparameter_summary)) {
    hp <- results$hyperparameter_summary[[m]]
    if (is.null(hp)) next
    hp$model   <- m
    hp$dataset <- dataset_name
    hp$target  <- results$target_var
    hp_rows <- c(hp_rows, list(hp))
  }

  if (length(hp_rows) > 0L) {
    # Different models have different hyperparameter columns; use rbind.fill logic
    all_col_names <- unique(unlist(lapply(hp_rows, colnames)))
    hp_combined <- do.call(rbind, lapply(hp_rows, function(df) {
      missing_cols <- setdiff(all_col_names, colnames(df))
      for (mc in missing_cols) df[[mc]] <- NA
      df[, all_col_names, drop = FALSE]
    }))
    rownames(hp_combined) <- NULL

    csv_hp_path <- file.path(output_dir,
                             paste0(prefix, "_hyperparameter_summary.csv"))
    tryCatch({
      utils::write.csv(hp_combined, file = csv_hp_path, row.names = FALSE)
      log_msg(paste0("Saved hyperparameter summary CSV: ", csv_hp_path))
      output_files$hyperparameters_csv <- csv_hp_path
    }, error = function(e) {
      log_msg(paste0("Failed to save HP CSV: ", conditionMessage(e)),
              level = "ERROR")
    })
  }

  # --- 6. Importance summary CSV (per model) ----------------------------------
  if (!is.null(results$importance_summary)) {
    imp_rows <- list()
    for (m in names(results$importance_summary)) {
      imp <- results$importance_summary[[m]]
      if (is.null(imp)) next
      imp$model   <- m
      imp$dataset <- dataset_name
      imp$target  <- results$target_var
      imp_rows <- c(imp_rows, list(imp))
    }
    if (length(imp_rows) > 0L) {
      imp_combined <- do.call(rbind, imp_rows)
      rownames(imp_combined) <- NULL
      csv_imp_path <- file.path(output_dir,
                                paste0(prefix, "_importance_summary.csv"))
      tryCatch({
        utils::write.csv(imp_combined, file = csv_imp_path, row.names = FALSE)
        log_msg(paste0("Saved importance summary CSV: ", csv_imp_path))
        output_files$importance_csv <- csv_imp_path
      }, error = function(e) {
        log_msg(paste0("Failed to save importance CSV: ", conditionMessage(e)),
                level = "ERROR")
      })
    }
  }

  # --- 7. Feature selection summary CSV ----------------------------------------
  if (!is.null(results$feature_selection_summary)) {
    sel_rows <- list()
    for (m in names(results$feature_selection_summary)) {
      sel <- results$feature_selection_summary[[m]]
      if (is.null(sel)) next
      sel$model   <- m
      sel$dataset <- dataset_name
      sel$target  <- results$target_var
      sel_rows <- c(sel_rows, list(sel))
    }
    if (length(sel_rows) > 0L) {
      sel_combined <- do.call(rbind, sel_rows)
      rownames(sel_combined) <- NULL
      csv_sel_path <- file.path(output_dir,
                                paste0(prefix, "_feature_selection.csv"))
      tryCatch({
        utils::write.csv(sel_combined, file = csv_sel_path, row.names = FALSE)
        log_msg(paste0("Saved feature selection CSV: ", csv_sel_path))
        output_files$feature_selection_csv <- csv_sel_path
      }, error = function(e) {
        log_msg(paste0("Failed to save feature selection CSV: ",
                        conditionMessage(e)),
                level = "ERROR")
      })
    }
  }

  log_msg(paste0("Model results saved: ", length(output_files),
                  " files to ", output_dir))

  invisible(output_files)
}


###############################################################################
# END OF 02_shared_functions.R
###############################################################################
