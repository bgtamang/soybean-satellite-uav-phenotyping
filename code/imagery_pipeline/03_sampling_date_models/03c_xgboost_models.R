#!/usr/bin/env Rscript
###############################################################################
#                                                                             #
#   03c_xgboost_models.R                                                      #
#   Soybean Remote Sensing Pipeline -- Sampling-date models: XGBoost          #
#                                                                             #
#   Trains XGBoost alone (early stopping after 20 rounds, at most 500         #
#   rounds) on the data, splits (same seeds), preprocessing and metrics of    #
#   03a_sampling_date_modeling.R, with the same output format.                #
#                                                                             #
#   Results: outputs/sampling_date/xgboost/                                   #
#                                                                             #
#   Usage:                                                                    #
#     Rscript 03_sampling_date_models/03c_xgboost_models.R                    #
#                                                                             #
#   Author:  Bishal G. Tamang                                                 #
#                                                                             #
###############################################################################


# =============================================================================
# 1. XGBOOST-ONLY PIPELINE FUNCTION
# =============================================================================
# This function follows run_modeling_pipeline() of 02_shared_functions.R but
# trains only XGBoost (early stopping after 20 rounds, at most 500 rounds).
# Same splits, preprocessing and metrics, so the results are comparable.

run_xgboost_only_pipeline <- function(data, dataset_name, target_var,
                                       target_info, config, log_file = NULL) {

  # --- Input validation -------------------------------------------------------
  if (!is.data.frame(data)) {
    stop("run_xgboost_only_pipeline: 'data' must be a data.frame.", call. = FALSE)
  }
  if (!target_var %in% colnames(data)) {
    stop("run_xgboost_only_pipeline: target '", target_var, "' not in data.",
         call. = FALSE)
  }
  required_cols <- c("Plot_ID", "Spacing", "Leaf_type")
  missing_cols <- setdiff(required_cols, colnames(data))
  if (length(missing_cols) > 0L) {
    stop("run_xgboost_only_pipeline: missing required columns: ",
         paste(missing_cols, collapse = ", "), call. = FALSE)
  }

  # --- XGBoost settings (the values of config.R, set explicitly) ---------
  config$models$xgboost$nrounds_max <- 500L
  config$models$xgboost$early_stop  <- 20L

  # --- Exclude donor-parent checks -------------------------------------------
  data <- filter_donor_checks(data, config)

  n_reps <- config$splitting$n_reps
  if (is.null(n_reps) || n_reps < 1L) n_reps <- 50L

  model_names <- c("xgboost")

  log_msg(paste0("=== XGBoost pipeline: ", dataset_name,
                  " | target: ", target_var,
                  " | n_reps: ", n_reps,
                  " | n_obs: ", nrow(data),
                  " | early_stop: 20, nrounds_max: 500 ==="),
          log_file = log_file)

  feature_cols_all <- identify_feature_cols(data, config)

  # --- Initialize collectors --------------------------------------------------
  all_metrics <- list(xgboost = vector("list", 0L))
  all_predictions <- vector("list", 0L)
  all_tuning <- list(xgboost = vector("list", 0L))
  all_importance <- list(xgboost = vector("list", 0L))
  all_selected_features <- list(xgboost = vector("list", 0L))

  split_tracking <- data.frame(
    rep        = integer(0),
    Plot_ID    = character(0),
    split      = character(0),
    stringsAsFactors = FALSE
  )

  pipeline_start <- proc.time()

  # ===========================================================================
  # MAIN LOOP: iterate over replications (same seeds as 03a)
  # ===========================================================================
  for (rep in seq_len(n_reps)) {

    rep_start <- proc.time()

    log_msg(paste0("--- Rep ", rep, "/", n_reps, " [", dataset_name, "] ---"),
            log_file = log_file)

    # --- (a) Deterministic seed (same as 03a) ---------------------------------
    seed <- get_rep_seed(rep, config)

    # --- (b) Plot-aware stratified split (same function, same seed) -----------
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

    if (nrow(splits$train) == 0L || nrow(splits$val) == 0L ||
        nrow(splits$test) == 0L) {
      log_msg(paste0("Skipping rep ", rep,
                      ": one or more splits are empty."),
              level = "WARN", log_file = log_file)
      next
    }

    # --- Track split assignments ----------------------------------------------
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

    # --- (e) Preprocess: impute missing values --------------------------------
    impute_result <- tryCatch(
      impute_missing_trainonly(
        X_train, X_val, X_test,
        method = config$preprocessing$imputation_method %||% "median"
      ),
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

    # --- (f) Remove near-zero variance features --------------------------------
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

    if (ncol(X_train) == 0L) {
      log_msg(paste0("Skipping rep ", rep,
                      ": no features remain after NZV removal."),
              level = "WARN", log_file = log_file)
      next
    }

    current_features <- colnames(X_train)

    # --- (g) Train XGBoost only -----------------------------------------------
    result <- safe_tryCatch(
      {
        trained <- train_xgboost(X_train, y_train, X_val, y_val, config)

        test_preds <- predict_model(trained, X_test, "xgboost")

        test_metrics <- calc_all_metrics(y_test, test_preds)

        imp <- tryCatch(
          get_importance(
            model_name     = "xgboost",
            trained_result = trained,
            X_train        = X_train,
            y_train        = y_train,
            X_test         = X_test,
            y_test         = y_test,
            feature_names  = current_features,
            config         = config
          ),
          error = function(e) {
            log_msg(paste0("Importance extraction failed for XGBOOST rep ",
                            rep, ": ", conditionMessage(e)),
                    level = "WARN", log_file = log_file)
            NULL
          }
        )

        list(
          metrics           = test_metrics,
          preds             = test_preds,
          tuning            = trained$best_params,
          importance        = imp,
          selected_features = NULL
        )
      },
      context  = paste0("XGBOOST rep ", rep, " [", dataset_name, "]"),
      log_file = log_file
    )

    if (!is.null(result)) {
      all_metrics$xgboost <- c(all_metrics$xgboost, list(result$metrics))

      pred_df <- data.frame(
        rep         = rep,
        model       = "xgboost",
        Plot_ID     = splits$test[["Plot_ID"]],
        observed    = y_test,
        predicted   = result$preds,
        stringsAsFactors = FALSE
      )
      all_predictions <- c(all_predictions, list(pred_df))

      all_tuning$xgboost <- c(all_tuning$xgboost, list(result$tuning))

      if (!is.null(result$importance)) {
        all_importance$xgboost <- c(all_importance$xgboost,
                                     list(result$importance))
      }

      log_msg(paste0("  XGBOOST | R2=", sprintf("%.3f", result$metrics$R2),
                      " RMSE=", sprintf("%.3f", result$metrics$RMSE)),
              log_file = log_file)
    }

    # --- GC every 10 reps -----------------------------------------------------
    if (rep %% 10L == 0L) {
      gc(verbose = FALSE)
      rep_elapsed <- (proc.time() - rep_start)["elapsed"]
      log_msg(paste0("GC after rep ", rep, " (", round(rep_elapsed, 1), "s)."),
              log_file = log_file)
    }

  }  # end rep loop

  pipeline_elapsed <- (proc.time() - pipeline_start)["elapsed"]
  log_msg(paste0("=== XGBoost pipeline complete: ", dataset_name,
                  " | ", format_duration(pipeline_elapsed), " ==="),
          log_file = log_file)

  # ===========================================================================
  # Aggregate metrics across reps
  # ===========================================================================
  ci_level <- config$ci$confidence_level %||% 0.95

  model_results <- list(
    xgboost = if (length(all_metrics$xgboost) >= 2L) {
      tryCatch(
        aggregate_metrics_across_reps(all_metrics$xgboost, ci_level = ci_level),
        error = function(e) {
          log_msg(paste0("Aggregation failed for XGBOOST: ",
                          conditionMessage(e)),
                  level = "ERROR", log_file = log_file)
          NULL
        }
      )
    } else {
      log_msg("XGBOOST has <2 successful reps. Cannot aggregate.",
              level = "WARN", log_file = log_file)
      NULL
    }
  )

  # --- Aggregate importance ---------------------------------------------------
  importance_summary <- list(
    xgboost = if (length(all_importance$xgboost) >= 2L) {
      tryCatch(
        aggregate_importance_across_reps(
          all_importance$xgboost,
          names(all_importance$xgboost[[1L]])
        ),
        error = function(e) NULL
      )
    } else NULL
  )

  # --- Feature selection (XGBoost has none) -----------------------------------
  feature_selection_summary <- list(xgboost = NULL)

  # --- Combine predictions ----------------------------------------------------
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
  hyperparameter_summary <- list(
    xgboost = if (length(all_tuning$xgboost) > 0L) {
      tryCatch({
        do.call(rbind, lapply(seq_along(all_tuning$xgboost), function(i) {
          params <- all_tuning$xgboost[[i]]
          df_row <- as.data.frame(lapply(params, function(x) x[1L]),
                                  stringsAsFactors = FALSE)
          df_row$rep <- i
          df_row
        }))
      }, error = function(e) NULL)
    } else NULL
  )

  # --- Per-model prediction aggregation ---------------------------------------
  predictions <- list(
    xgboost = if (nrow(predictions_df) > 0L) {
      sub_df <- predictions_df
      plot_ids <- unique(sub_df$Plot_ID)
      agg_obs  <- vapply(plot_ids, function(pid) {
        median(sub_df$observed[sub_df$Plot_ID == pid], na.rm = TRUE)
      }, numeric(1L))
      agg_pred <- vapply(plot_ids, function(pid) {
        median(sub_df$predicted[sub_df$Plot_ID == pid], na.rm = TRUE)
      }, numeric(1L))
      data.frame(Plot_ID = plot_ids, observed = agg_obs,
                 predicted = agg_pred, stringsAsFactors = FALSE)
    } else NULL
  )

  # ===========================================================================
  # Return results (same structure as run_modeling_pipeline)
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
# 2. RUN SCRIPT (only runs when executed directly, not when sourced)
# =============================================================================

if (!exists("XGBOOST_LIB_ONLY")) {

  # --- Setup ------------------------------------------------------------------
  .get_script_dir <- function() {
    args <- commandArgs(trailingOnly = FALSE)
    file_arg <- grep("^--file=", args, value = TRUE)
    if (length(file_arg) > 0L) {
      return(dirname(normalizePath(sub("^--file=", "", file_arg[1L]),
                                   winslash = "/")))
    }
    return(getwd())
  }

  SCRIPT_DIR   <- .get_script_dir()
  PROJECT_ROOT <- normalizePath(file.path(SCRIPT_DIR, ".."), winslash = "/",
                                 mustWork = FALSE)

  if (!file.exists(file.path(PROJECT_ROOT, "config", "config.R"))) {
    PROJECT_ROOT <- normalizePath(getwd(), winslash = "/")
  }
  if (!file.exists(file.path(PROJECT_ROOT, "config", "config.R"))) {
    stop("Cannot locate project root. Looked for config/config.R.",
         call. = FALSE)
  }

  source(file.path(PROJECT_ROOT, "config", "packages.R"))
  source(file.path(PROJECT_ROOT, "config", "config.R"))

  if (nchar(Sys.getenv("SLURM_JOB_ID", unset = "")) > 0L) {
    source(file.path(PROJECT_ROOT, "config", "config_hpc.R"))
  }

  source(file.path(PROJECT_ROOT, "R", "utils_common.R"))
  source_utilities(PROJECT_ROOT)
  source(file.path(PROJECT_ROOT, "02_single_date_models",
                   "02_shared_functions.R"))
  load_packages(verbose = FALSE, exclude_groups = "spatial")

  # --- Build parameter grid (same as 03a) -----------------------------------
  datasets <- c("SF_UAV", "EF_UAV", "SF_SATELLITE", "EF_SATELLITE")

  find_lai_timepoints <- function(dataset) {
    data_file <- file.path(CONFIG$paths$data_processed,
                            paste0(dataset, "_harmonized.csv"))
    if (!file.exists(data_file)) return(character(0))
    data <- tryCatch(
      utils::read.csv(data_file, stringsAsFactors = FALSE),
      error = function(e) data.frame()
    )
    if (!"LAI_TP_Matched" %in% colnames(data)) return(character(0))
    tps <- unique(data$LAI_TP_Matched)
    tps <- tps[!is.na(tps) & nchar(tps) > 0]
    sort(tps)
  }

  log_msg("=== Sampling-date models: XGBoost ===")

  grid_rows <- list()
  task_counter <- 0L

  for (ds in datasets) {
    lai_tps <- find_lai_timepoints(ds)
    if (length(lai_tps) == 0L) next
    tp_check_file <- file.path(CONFIG$paths$data_processed,
                                paste0(ds, "_harmonized.csv"))
    tp_check_data <- tryCatch(
      utils::read.csv(tp_check_file, nrows = 1, stringsAsFactors = FALSE),
      error = function(e) data.frame()
    )
    for (tp in lai_tps) {
      lai_col <- paste0("LAI_", tp)
      if (lai_col %in% colnames(tp_check_data)) {
        task_counter <- task_counter + 1L
        grid_rows[[task_counter]] <- data.frame(
          task_id   = task_counter,
          dataset   = ds,
          target    = lai_col,
          timepoint = tp,
          stringsAsFactors = FALSE
        )
      }
    }
  }

  if (length(grid_rows) == 0L) {
    stop("No tasks generated. Check that data files exist.", call. = FALSE)
  }

  param_grid <- do.call(rbind, grid_rows)
  rownames(param_grid) <- NULL
  n_tasks <- nrow(param_grid)

  log_msg(paste0("  Total tasks: ", n_tasks))

  # --- Detect environment and execute -----------------------------------------
  env <- detect_environment()

  if (env == "slurm") {

    message("")
    message("===================================================================")
    message("  Sampling-date models, XGBoost: HPC / SLURM mode")
    message("===================================================================")
    message("  Tasks: ", n_tasks)
    message("")
    message("  To submit:")
    message("    bash 03_sampling_date_models/slurm/03c_xgboost_generator.sh")
    message("    sbatch --array=1-<tasks> 03_sampling_date_models/slurm/03c_xgboost_submit.sh")
    message("")
    message("===================================================================")

  } else {

    log_msg("Running the XGBoost models locally (sequential execution).")
    total_start <- proc.time()

    for (i in seq_len(n_tasks)) {
      row <- param_grid[i, ]

      log_msg(paste0("--- Task ", i, "/", n_tasks, ": ",
                      row$dataset, " | ", row$target, " | ",
                      row$timepoint, " ---"))

      task_start <- proc.time()

      tryCatch({
        data_file <- file.path(CONFIG$paths$data_processed,
                                paste0(row$dataset, "_harmonized.csv"))
        data <- load_dataset(data_file, name = row$dataset)

        tp_data <- prepare_timepoint_data(data, "LAI_TP_Matched",
                                           row$timepoint,
                                           row$target, CONFIG)

        if (tp_data$n_plots < 10L) {
          log_msg(paste0("  SKIPPED: only ", tp_data$n_plots, " plots."),
                  level = "WARN")
          next
        }

        target_info <- list(label = row$target, type = "lai_individual")

        ds_name    <- paste0(row$dataset, "_LAI_", row$timepoint)
        output_dir <- file.path(CONFIG$paths$outputs_sampling_date,
                                "xgboost")
        log_file   <- file.path(CONFIG$paths$outputs_logs,
                                paste0("sampling_date_xgboost_", ds_name, ".log"))

        ensure_dir(output_dir)

        results <- run_xgboost_only_pipeline(tp_data$data, ds_name, row$target,
                                              target_info, CONFIG, log_file)

        save_model_results(results, output_dir, ds_name, target_info, "local")

      }, error = function(e) {
        log_msg(paste0("  FAILED: ", conditionMessage(e)), level = "ERROR")
      })

      task_elapsed <- (proc.time() - task_start)["elapsed"]
      log_msg(paste0("  Task ", i, " completed in ",
                      format_duration(task_elapsed)))

      rm(data)
      gc(verbose = FALSE)
    }

    total_elapsed <- (proc.time() - total_start)["elapsed"]
    log_msg(paste0("=== XGBoost models COMPLETE === ",
                    n_tasks, " tasks | ",
                    format_duration(total_elapsed)))
  }
}


###############################################################################
# END OF 03c_xgboost_models.R
###############################################################################
