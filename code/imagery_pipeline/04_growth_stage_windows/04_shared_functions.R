###############################################################################
#                                                                             #
#   04_shared_functions.R                                                     #
#   Soybean Remote Sensing Pipeline -- Growth-stage window models             #
#                                                                             #
#   Shared functions of the growth-stage window models: data preparation      #
#   for one growth stage and the modeling loop used by the scripts of         #
#   this step.                                                                #
#                                                                             #
#   Growth Stage Definitions:                                                 #
#     Soybean phenological stages grouped by Days After Planting (DAP),       #
#     on the staging scale of Fehr & Caviness (1977):                         #
#       Vegetative:    DAP  0--45  (VE through V6/V7)                         #
#       Reproductive:  DAP 46--80  (R1 through R5/R6)                         #
#       Maturity:      DAP 81+     (R7 onward / senescence)                   #
#     All boundaries are read from CONFIG$data$growth_stages.                 #
#                                                                             #
#   Functions:                                                                #
#     get_growth_stage_timepoints() -- assign timepoints to growth stages     #
#     prepare_growth_stage_data()   -- aggregate features within a stage      #
#     run_growth_stage_pipeline()   -- modeling loop (models x N reps)        #
#     save_window_results()         -- write RDS + CSV outputs                #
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
# get_growth_stage_timepoints()
# =============================================================================
#' Assign timepoints to growth stages based on DAP boundaries
#'
#' Uses config$data$growth_stages to determine which growth stage each
#' observation belongs to.  The DAP column in the data is compared against
#' the stage boundaries defined in config.
#'
#' The config defines the boundaries:
#'   Vegetative:    dap_min =  0, dap_max =  45
#'   Reproductive:  dap_min = 46, dap_max =  80
#'   Maturity:      dap_min = 81, dap_max = Inf
#'
#' @param data      Data.frame. Must contain a "DAP" column (Days After
#'   Planting).
#' @param config    List. Pipeline configuration.  Must contain
#'   config$data$growth_stages -- a named list where each element has
#'   $label, $dap_min, $dap_max.
#' @return Data.frame with an added or updated "Growth_Stage" column.
#'   The Growth_Stage values are the stage labels (e.g., "Vegetative",
#'   "Reproductive", "Maturity").  Rows whose DAP does not fall into
#'   any defined stage receive NA.

get_growth_stage_timepoints <- function(data, config) {

  # --- Input validation -------------------------------------------------------
  if (!is.data.frame(data)) {
    stop("get_growth_stage_timepoints: 'data' must be a data.frame.",
         call. = FALSE)
  }
  if (!"DAP" %in% colnames(data)) {
    stop("get_growth_stage_timepoints: 'DAP' column not found in data.",
         call. = FALSE)
  }
  if (is.null(config$data$growth_stages)) {
    stop("get_growth_stage_timepoints: config$data$growth_stages is not defined.",
         call. = FALSE)
  }

  gs_defs <- config$data$growth_stages

  # --- Assign growth stage to each row ----------------------------------------
  data$Growth_Stage <- NA_character_

  for (stage_name in names(gs_defs)) {
    stage <- gs_defs[[stage_name]]
    dap_min <- stage$dap_min
    dap_max <- stage$dap_max
    label   <- stage$label

    if (is.null(dap_min) || is.null(dap_max) || is.null(label)) {
      log_msg(paste0("Skipping malformed growth stage definition: ",
                      stage_name), level = "WARN")
      next
    }

    mask <- !is.na(data$DAP) & data$DAP >= dap_min & data$DAP <= dap_max
    data$Growth_Stage[mask] <- label
  }

  # --- Report -----------------------------------------------------------------
  n_assigned <- sum(!is.na(data$Growth_Stage))
  n_na       <- sum(is.na(data$Growth_Stage))

  log_msg(paste0("Growth stage assignment: ", n_assigned, " rows assigned, ",
                  n_na, " rows unassigned."))

  if (n_assigned > 0L) {
    stage_table <- table(data$Growth_Stage)
    log_msg(paste0("  Stage counts: ",
                    paste(names(stage_table), "=", as.integer(stage_table),
                          collapse = ", ")))
  }

  data
}


# =============================================================================
# prepare_growth_stage_data()
# =============================================================================
#' Aggregate spectral features within a growth stage per plot
#'
#' Filters data to observations belonging to the specified growth stage
#' (or all stages), groups by Plot_ID, and computes temporal summary
#' statistics (mean, max, min, sd, cv) for each feature column within
#' the stage window.
#'
#' Feature naming convention:
#'   {feature}_gs_{stage}_{statistic}
#'   e.g., "NDVI_Mean_gs_vegetative_mean", "NDVI_Mean_gs_vegetative_sd"
#'
#' NO imputation is performed here.  Imputation happens inside the
#' train/val/test split loop to prevent data leakage.
#'
#' @param data          Data.frame. The full harmonized dataset with a
#'   Growth_Stage column (or DAP column to assign stages).
#' @param feature_cols  Character vector. Names of feature columns to
#'   aggregate.
#' @param growth_stage  Character. One of "Vegetative", "Reproductive",
#'   or "Maturity".
#' @param target_var    Character. Name of the target variable column.
#' @param config        List. Pipeline configuration.
#' @return A data.frame with one row per Plot_ID and columns:
#'   Plot_ID, metadata columns, target variable, and growth-stage-aggregated
#'   feature columns.
#' @details Inf and NaN values are replaced with NA.  Columns that are
#'   entirely NA within a plot are left as NA.

prepare_growth_stage_data <- function(data, feature_cols, growth_stage,
                                      target_var, config) {

  # --- Input validation -------------------------------------------------------
  if (!is.data.frame(data)) {
    stop("prepare_growth_stage_data: 'data' must be a data.frame.",
         call. = FALSE)
  }
  if (!"Plot_ID" %in% colnames(data)) {
    stop("prepare_growth_stage_data: 'Plot_ID' column required.",
         call. = FALSE)
  }
  if (!target_var %in% colnames(data)) {
    stop("prepare_growth_stage_data: target variable '", target_var,
         "' not found in data.", call. = FALSE)
  }
  if (!"Growth_Stage" %in% colnames(data)) {
    stop("prepare_growth_stage_data: 'Growth_Stage' column required. ",
         "Run get_growth_stage_timepoints() first.", call. = FALSE)
  }

  # --- Determine which stage to process ----------------------------------------
  stage_labels <- growth_stage

  # --- Metadata columns to preserve (first value per plot) --------------------
  meta_keep <- c("BC3_ID", "Ortho_ID", "Loc_ID", "Spacing", "Leaf_type", "Location", "Line")
  meta_keep <- intersect(meta_keep, colnames(data))

  # --- Restrict feature_cols to those present and numeric ---------------------
  feature_cols <- intersect(feature_cols, colnames(data))
  numeric_mask <- vapply(data[, feature_cols, drop = FALSE], is.numeric,
                         logical(1))
  feature_cols <- feature_cols[numeric_mask]

  if (length(feature_cols) == 0L) {
    stop("prepare_growth_stage_data: no numeric feature columns found.",
         call. = FALSE)
  }

  # --- Aggregate per stage ----------------------------------------------------
  plots    <- unique(data$Plot_ID)
  n_plots  <- length(plots)
  agg_suffixes <- c("_mean", "_max", "_min", "_sd", "_cv")

  # Build all aggregated feature names across all requested stages
  all_agg_cols <- character(0)
  for (sl in stage_labels) {
    stage_tag <- tolower(gsub("[^A-Za-z0-9]", "_", sl))
    for (fc in feature_cols) {
      for (suf in agg_suffixes) {
        all_agg_cols <- c(all_agg_cols,
                          paste0(fc, "_gs_", stage_tag, suf))
      }
    }
  }

  # Pre-allocate result matrix
  agg_matrix <- matrix(NA_real_, nrow = n_plots, ncol = length(all_agg_cols))
  colnames(agg_matrix) <- all_agg_cols

  # Pre-allocate metadata
  meta_df <- data.frame(Plot_ID = plots, stringsAsFactors = FALSE)
  for (mc in meta_keep) {
    meta_df[[mc]] <- character(n_plots)
  }
  meta_df[[target_var]] <- numeric(n_plots)

  for (i in seq_len(n_plots)) {
    plot_rows <- which(data$Plot_ID == plots[i])
    plot_data <- data[plot_rows, , drop = FALSE]

    # Metadata: take first value
    for (mc in meta_keep) {
      meta_df[[mc]][i] <- as.character(plot_data[[mc]][1L])
    }
    # Target: take first value (should be constant within plot)
    meta_df[[target_var]][i] <- plot_data[[target_var]][1L]

    # --- Aggregate each stage ------------------------------------------------
    col_offset <- 0L
    for (sl in stage_labels) {
      # Filter to this growth stage
      stage_rows <- which(plot_data$Growth_Stage == sl)
      stage_data <- plot_data[stage_rows, , drop = FALSE]

      for (j in seq_along(feature_cols)) {
        fc <- feature_cols[j]
        base_idx <- col_offset + (j - 1L) * 5L

        if (nrow(stage_data) == 0L) {
          # No data for this stage; leave as NA
          next
        }

        vals <- stage_data[[fc]]
        vals_clean <- vals[!is.na(vals)]

        if (length(vals_clean) == 0L) {
          next
        }

        m  <- mean(vals_clean)
        mx <- max(vals_clean)
        mn <- min(vals_clean)
        s  <- if (length(vals_clean) > 1L) sd(vals_clean) else NA_real_
        cv <- if (!is.na(s) && abs(m) > .Machine$double.eps) s / abs(m) else NA_real_

        agg_matrix[i, base_idx + 1L] <- m
        agg_matrix[i, base_idx + 2L] <- mx
        agg_matrix[i, base_idx + 3L] <- mn
        agg_matrix[i, base_idx + 4L] <- s
        agg_matrix[i, base_idx + 5L] <- cv
      }

      col_offset <- col_offset + length(feature_cols) * 5L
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
                    " plots with NA target after growth stage aggregation."))
    result <- result[!na_target, , drop = FALSE]
  }

  n_agg_features <- length(all_agg_cols)
  log_msg(paste0("Growth stage aggregation complete [", growth_stage, "]: ",
                  nrow(result), " plots, ", n_agg_features,
                  " aggregated features."))

  result
}


# =============================================================================
# run_growth_stage_pipeline()
# =============================================================================
#' Modeling pipeline of the growth-stage window models: models x N repeated splits
#'
#' For each repetition:
#'   1. Create plot-aware stratified split (train / val / test)
#'   2. Preprocess features (imputation + NZV removal) using TRAIN-ONLY
#'      statistics
#'   3. Train each model with hyperparameter tuning on the validation set
#'   4. Predict and evaluate on held-out test set
#'   5. Extract feature importance (permutation for SVM, native for others)
#'
#' R-squared is computed as 1 - SS_res / SS_tot.
#' Plot-aware splitting prevents same plot in train AND test.
#' Growth stage boundaries are from config.
#'
#' @param data          Data.frame. Growth-stage aggregated data with one row
#'   per Plot_ID.  Must contain Plot_ID, Spacing, Leaf_type, and the target.
#' @param dataset_name  Character. Descriptive name (e.g., "SF_UAV_vegetative").
#' @param growth_stage  Character. The growth stage label for metadata
#'   (e.g., "Vegetative", "Reproductive", "Maturity").
#' @param target_var    Character. Name of the target variable column.
#' @param config        List. Full pipeline configuration.
#' @param log_file      Character or NULL. Path to a log file.
#' @return A list with elements:
#'   \describe{
#'     \item{model_results}{Named list: per-model aggregated metrics.}
#'     \item{all_predictions}{Data.frame of per-rep per-model test predictions.}
#'     \item{hyperparameter_summary}{List: per-model best hyperparameters.}
#'     \item{importance_summary}{List: per-model aggregated feature importance.}
#'     \item{split_tracking}{Data.frame of plot-to-split assignments.}
#'     \item{config_snapshot}{The config list at time of run.}
#'     \item{dataset_name}{Character.}
#'     \item{target_var}{Character.}
#'     \item{growth_stage}{Character.}
#'     \item{n_reps_completed}{Integer.}
#'     \item{total_time_seconds}{Numeric.}
#'   }

run_growth_stage_pipeline <- function(data, dataset_name, growth_stage,
                                      target_var, config, log_file = NULL) {

  # --- Input validation -------------------------------------------------------
  if (!is.data.frame(data)) {
    stop("run_growth_stage_pipeline: 'data' must be a data.frame.",
         call. = FALSE)
  }
  if (!target_var %in% colnames(data)) {
    stop("run_growth_stage_pipeline: target '", target_var, "' not in data.",
         call. = FALSE)
  }
  required_cols <- c("Plot_ID", "Spacing", "Leaf_type")
  missing_cols <- setdiff(required_cols, colnames(data))
  if (length(missing_cols) > 0L) {
    stop("run_growth_stage_pipeline: missing required columns: ",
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

  log_msg(paste0("=== Starting growth-stage window pipeline: ", dataset_name,
                  " | stage: ", growth_stage,
                  " | target: ", target_var,
                  " | models: ", paste(model_names, collapse = ","),
                  " | n_reps: ", n_reps,
                  " | n_obs: ", nrow(data),
                  " | n_plots: ", length(unique(data$Plot_ID)), " ==="),
          log_file = log_file)

  # --- Dynamic LM feature sequence -------------------------------------------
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
  all_metrics <- setNames(
    lapply(model_names, function(m) vector("list", 0L)),
    model_names
  )

  all_predictions <- vector("list", 0L)

  all_tuning <- setNames(
    lapply(model_names, function(m) vector("list", 0L)),
    model_names
  )

  all_importance <- setNames(
    lapply(model_names, function(m) vector("list", 0L)),
    model_names
  )

  # Per-model selected features lists (for models with explicit selection)
  all_selected_features <- setNames(
    lapply(model_names, function(m) vector("list", 0L)),
    model_names
  )

  split_tracking <- data.frame(
    rep     = integer(0),
    Plot_ID = character(0),
    split   = character(0),
    stringsAsFactors = FALSE
  )

  pipeline_start <- proc.time()

  # ===========================================================================
  # MAIN LOOP: iterate over replications
  # ===========================================================================
  for (rep in seq_len(n_reps)) {

    rep_start <- proc.time()

    log_msg(paste0("--- Rep ", rep, "/", n_reps, " [", dataset_name,
                    " | ", growth_stage, "] ---"),
            log_file = log_file)

    # --- (a) Deterministic seed -----------------------------------------------
    seed <- get_rep_seed(rep, config)

    # --- (b) Plot-aware stratified split ----------------------------
    splits <- safe_tryCatch(
      create_plot_aware_split(data, target_var, config, seed),
      context  = paste0("Split rep ", rep, " [", dataset_name, "]"),
      log_file = log_file
    )

    if (is.null(splits)) {
      log_msg(paste0("Skipping rep ", rep, " due to split failure."),
              level = "WARN", log_file = log_file)
      next
    }

    # Check splits are not empty
    if (nrow(splits$train) == 0L || nrow(splits$val) == 0L ||
        nrow(splits$test) == 0L) {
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
      data.frame(rep = rep, Plot_ID = splits$val_plots,   split = "val",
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
    X_val   <- as.matrix(splits$val[, feature_cols, drop = FALSE])
    y_val   <- splits$val[[target_var]]
    X_test  <- as.matrix(splits$test[, feature_cols, drop = FALSE])
    y_test  <- splits$test[[target_var]]

    # --- (e) Preprocess: impute missing values (TRAIN stats only) -------------
    # ALL preprocessing inside the rep loop using
    # training-set statistics ONLY to prevent data leakage.
    impute_result <- safe_tryCatch(
      impute_missing_trainonly(
        X_train, X_val, X_test,
        method = config$preprocessing$imputation_method %||% "median"
      ),
      context  = paste0("Imputation rep ", rep, " [", dataset_name, "]"),
      log_file = log_file
    )

    if (is.null(impute_result)) {
      log_msg(paste0("Skipping rep ", rep, " due to imputation failure."),
              level = "WARN", log_file = log_file)
      next
    }

    X_train <- impute_result$X_train
    X_val   <- impute_result$X_val
    X_test  <- impute_result$X_test

    # --- (f) Remove near-zero variance features (TRAIN stats only) ------------
    nzv_result <- safe_tryCatch(
      remove_nzv_trainonly(
        X_train, X_val, X_test,
        freq_cut   = config$preprocessing$nzv_freq_cut   %||% 95/5,
        unique_cut = config$preprocessing$nzv_unique_cut %||% 10
      ),
      context  = paste0("NZV rep ", rep, " [", dataset_name, "]"),
      log_file = log_file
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

    current_features <- colnames(X_train)

    # --- (g) Train each model -------------------------------------------------
    for (model_name in model_names) {

      result <- safe_tryCatch(
        {
          # Train (scaling handled inside train_* wrappers for models that
          # need it: lasso, ridge, pls, svm)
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

          # Compute test metrics (R2 = 1 - SS_res/SS_tot)
          test_metrics <- calc_all_metrics(y_test, test_preds)

          # Extract feature importance
          # permutation importance for SVM, native for others
          imp <- tryCatch(
            get_importance(
              model_name     = model_name,
              trained_result = trained,
              X_train        = X_train,
              y_train        = y_train,
              X_test         = X_test,
              y_test         = y_test,
              feature_names  = current_features,
              config         = config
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
          rep       = rep,
          model     = model_name,
          Plot_ID   = splits$test[["Plot_ID"]],
          observed  = y_test,
          predicted = result$preds,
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
      # If result is NULL, the error was already logged by safe_tryCatch;
      # we simply skip this model for this rep.

    }  # end model loop

    # --- Garbage collection every 10 reps -------------------------------------
    if (rep %% 10L == 0L) {
      gc(verbose = FALSE)
      rep_elapsed <- (proc.time() - rep_start)["elapsed"]
      log_msg(paste0("GC after rep ", rep, " (", round(rep_elapsed, 1), "s)."),
              log_file = log_file)
    }

    # --- Checkpoint every N reps ----------------------------------------------
    if (rep %% checkpoint_interval == 0L &&
        !is.null(config$reproducibility$save_rds) &&
        isTRUE(config$reproducibility$save_rds)) {

      checkpoint_dir <- file.path(config$paths$outputs_growth_stage_windows, "checkpoints")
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
                  paste0(dataset_name, "_", growth_stage, "_", target_var,
                         "_checkpoint_rep", rep, ".rds")),
        label = paste0(dataset_name, " ", growth_stage, " rep ", rep)
      )
    }

  }  # end rep loop

  pipeline_elapsed <- (proc.time() - pipeline_start)["elapsed"]
  log_msg(paste0("=== Pipeline complete: ", dataset_name, " | ",
                  growth_stage, " | ", format_duration(pipeline_elapsed),
                  " ==="),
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
  predictions <- setNames(
    lapply(model_names, function(m) {
      sub_df <- predictions_df[predictions_df$model == m, , drop = FALSE]
      if (nrow(sub_df) == 0L) return(NULL)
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
    growth_stage               = growth_stage,
    n_reps_completed           = n_reps,
    total_time_seconds         = as.numeric(pipeline_elapsed)
  )
}


# =============================================================================
# save_window_results()
# =============================================================================
#' Save growth-stage window results to RDS and CSV files
#'
#' Writes the full results object as an RDS file and extracts summary tables
#' as CSV files for easier inspection and downstream consumption.
#'
#' @param results     List. Output of run_growth_stage_pipeline().
#' @param output_dir  Character. Directory to write outputs to.
#' @param dataset_name Character. Used for constructing file names.
#' @param growth_stage Character. Growth stage label for file naming.
#' @param task_id     Integer or character. SLURM task ID or "local".
#' @return Invisible list of output file paths.

save_window_results <- function(results, output_dir, dataset_name,
                                growth_stage, task_id = "local") {

  ensure_dir(output_dir)

  # --- File name prefix -------------------------------------------------------
  prefix <- paste0(dataset_name, "_", growth_stage, "_", results$target_var)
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
    mr$model        <- m
    mr$dataset      <- dataset_name
    mr$growth_stage <- growth_stage
    mr$target       <- results$target_var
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
    hp$model        <- m
    hp$dataset      <- dataset_name
    hp$growth_stage <- growth_stage
    hp$target       <- results$target_var
    hp_rows <- c(hp_rows, list(hp))
  }

  if (length(hp_rows) > 0L) {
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

  # --- 6. Importance summary CSV ----------------------------------------------
  if (!is.null(results$importance_summary)) {
    imp_rows <- list()
    for (m in names(results$importance_summary)) {
      imp <- results$importance_summary[[m]]
      if (is.null(imp)) next
      imp$model        <- m
      imp$dataset      <- dataset_name
      imp$growth_stage <- growth_stage
      imp$target       <- results$target_var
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
      sel$model        <- m
      sel$dataset      <- dataset_name
      sel$growth_stage <- growth_stage
      sel$target       <- results$target_var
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

  log_msg(paste0("Growth-stage window results saved: ", length(output_files),
                  " files to ", output_dir))

  invisible(output_files)
}


###############################################################################
# END OF 04_shared_functions.R
###############################################################################
