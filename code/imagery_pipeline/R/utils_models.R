###############################################################################
## utils_models.R
## ---------------------------------------------------------------------------
## Soybean Remote Sensing Pipeline -- Machine-Learning Model Wrappers
##
## Seven regression models with a unified train / predict interface:
##   LASSO, Ridge, OLS (stepwise-correlation), PLS, Random Forest, XGBoost, SVM
##
## Design principles
## -----------------
## 1. Scaling is applied *inside* the wrapper for scale-sensitive models
##    (LASSO, Ridge, PLS, SVM) via utils_preprocessing::scale_features_trainonly().
##    The caller never needs to pre-scale data.
## 2. Hyper-parameter selection uses a held-out VALIDATION set by default
##    (k-fold CV within the training set when config$tuning$cv_folds is set);
##    the test set is never used for tuning.
## 3. The best parameters are chosen by minimizing validation RMSE.
## 4. After selection, the final model is retrained on training data with those
##    best parameters.
## 5. Every train_*() function returns a standardized list so downstream code
##    is model-agnostic.
##
## Dependencies (assumed sourced by the caller, NOT sourced here):
##   - utils_preprocessing.R   (scale_features_trainonly)
##   - utils_metrics.R         (calc_all_metrics)
##
## Required CRAN packages: glmnet, pls, randomForest, xgboost, e1071
###############################################################################


# ============================================================================
# Internal helpers
# ============================================================================

#' Compute root-mean-square error between two numeric vectors
#' @param actual  Numeric vector of observed values.
#' @param predicted  Numeric vector of predicted values.
#' @return Scalar RMSE.
#' @keywords internal
.rmse <- function(actual, predicted) {

  stopifnot(length(actual) == length(predicted))
  sqrt(mean((actual - predicted)^2))
}


#' Convert a matrix / data.frame to a plain numeric matrix
#' @param x  Matrix, data.frame, or tibble.
#' @return A numeric matrix.
#' @keywords internal
.ensure_matrix <- function(x) {
  if (is.data.frame(x)) x <- as.matrix(x)
  if (!is.matrix(x))    x <- matrix(x, ncol = 1)
  storage.mode(x) <- "double"
  x
}


#' Log a message to console and optionally to a file
#' @param msg  Character string to log.
#' @param log_file  Path to log file or NULL.
#' @keywords internal
.log_msg <- function(msg, log_file = NULL) {
  timestamped <- paste0("[", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "] ", msg)
  message(timestamped)
  if (!is.null(log_file)) {
    tryCatch(
      cat(timestamped, "\n", file = log_file, append = TRUE),
      error = function(e) warning("Could not write to log file: ", log_file)
    )
  }
}


# ============================================================================
# LASSO  (glmnet, alpha = 1)
# ============================================================================

#' Train a LASSO regression model
#'
#' L1 regularization performs automatic feature selection (Tibshirani 1996).
#'
#' Features are scaled internally via \code{scale_features_trainonly()} so that
#' the penalty is applied equitably across predictors.  The lambda grid is
#' searched exhaustively on the validation set; the value with the lowest
#' validation RMSE is selected, and the final model is refit on the full
#' (scaled) training data.
#'
#' @param X_train  Numeric matrix of training predictors (n_train x p).
#' @param y_train  Numeric vector of training responses (length n_train).
#' @param X_val    Numeric matrix of validation predictors (n_val x p).
#' @param y_val    Numeric vector of validation responses (length n_val).
#' @param config   Pipeline configuration list (CONFIG of config/config.R).
#'   Expected entries:
#'   \describe{
#'     \item{config$models$lasso$lambda_seq}{Numeric vector of lambda values
#'       to evaluate.}
#'   }
#' @return A list with components:
#'   \describe{
#'     \item{model}{A \code{glmnet} object fit with the best lambda.}
#'     \item{best_params}{Named list: \code{list(alpha = 1, lambda = <best>)}.}
#'     \item{val_rmse}{Scalar validation RMSE at the best lambda.}
#'     \item{scale_params}{List returned by \code{scale_features_trainonly()}.}
#'     \item{tuning_time}{Elapsed time (seconds) for the full tuning process.}
#'     \item{tuning_details}{Data frame of lambda vs validation RMSE.}
#'   }
#' @export
train_lasso <- function(X_train, y_train, X_val, y_val, config) {

  # --- Input validation -------------------------------------------------------
  X_train <- .ensure_matrix(X_train)
  X_val   <- .ensure_matrix(X_val)
  stopifnot(is.numeric(y_train), is.numeric(y_val))
  stopifnot(nrow(X_train) == length(y_train))
  stopifnot(nrow(X_val)   == length(y_val))
  stopifnot(ncol(X_train) == ncol(X_val))

  lambda_seq <- config$models$lasso$lambda_seq
  if (is.null(lambda_seq) || length(lambda_seq) == 0) {
    stop("config$models$lasso$lambda_seq must be a non-empty numeric vector.")
  }

  cv_folds <- config$tuning$cv_folds
  t0 <- proc.time()

  # --- Scale features (training stats only) -----------------------------------
  scaled <- scale_features_trainonly(X_train, X_val)
  X_train_sc <- scaled$X_train
  X_val_sc   <- scaled$X_val

  if (!is.null(cv_folds) && cv_folds > 0L) {
    # === CV-based tuning =====================================================
    foldid <- config$tuning$.foldid
    if (is.null(foldid)) {
      foldid <- sample(rep_len(seq_len(cv_folds), nrow(X_train_sc)))
    }
    cv_fit <- glmnet::cv.glmnet(X_train_sc, y_train, alpha = 1,
                                 lambda = lambda_seq, nfolds = cv_folds,
                                 foldid = foldid, standardize = FALSE)
    best_lambda <- cv_fit$lambda.min
    best_rmse   <- sqrt(cv_fit$cvm[cv_fit$lambda == best_lambda])
    tuning_details <- data.frame(lambda   = cv_fit$lambda,
                                  cv_rmse  = sqrt(cv_fit$cvm),
                                  stringsAsFactors = FALSE)
  } else {
    # === Validation-set tuning (default) ====================================
    fit_path <- glmnet::glmnet(X_train_sc, y_train, alpha = 1,
                                lambda = lambda_seq, standardize = FALSE)
    pred_mat <- predict(fit_path, newx = X_val_sc, s = lambda_seq)
    val_rmses <- apply(pred_mat, 2, function(preds) .rmse(y_val, preds))
    names(val_rmses) <- lambda_seq
    best_idx    <- which.min(val_rmses)
    best_lambda <- lambda_seq[best_idx]
    best_rmse   <- val_rmses[best_idx]
    tuning_details <- data.frame(lambda   = lambda_seq,
                                  val_rmse = val_rmses,
                                  stringsAsFactors = FALSE)
  }

  # --- Retrain final model on full training data with best lambda -------------
  final_model <- glmnet::glmnet(X_train_sc, y_train, alpha = 1,
                                lambda = best_lambda, standardize = FALSE)

  elapsed <- (proc.time() - t0)["elapsed"]

  list(
    model          = final_model,
    best_params    = list(alpha = 1, lambda = best_lambda),
    val_rmse       = best_rmse,
    scale_params   = scaled$scale_params,
    tuning_time    = as.numeric(elapsed),
    tuning_details = tuning_details
  )
}


#' Predict from a trained LASSO model
#'
#' Applies saved scaling parameters and returns predictions at the best lambda.
#'
#' @param trained_result  List returned by \code{train_lasso()}.
#' @param X_new  Numeric matrix of new observations (n x p).
#' @return Numeric prediction vector of length n.
#' @export
predict_lasso <- function(trained_result, X_new) {

  X_new <- .ensure_matrix(X_new)

  # Apply same scaling that was used during training
  sp <- trained_result$scale_params
  X_new_sc <- scale(X_new, center = sp$center, scale = sp$scale)

  preds <- predict(trained_result$model, newx = X_new_sc,
                   s = trained_result$best_params$lambda)
  as.numeric(preds)
}


# ============================================================================
# Ridge  (glmnet, alpha = 0)
# ============================================================================

#' Train a Ridge regression model
#'
#' L2 regularization handles multicollinearity without zeroing coefficients
#' (Hoerl & Kennard 1970).
#'
#' @inheritParams train_lasso
#' @param config  Expected entry: \code{config$models$ridge$lambda_seq}.
#' @return Same structure as \code{train_lasso()} but with \code{alpha = 0}.
#' @export
train_ridge <- function(X_train, y_train, X_val, y_val, config) {

  # --- Input validation -------------------------------------------------------
  X_train <- .ensure_matrix(X_train)
  X_val   <- .ensure_matrix(X_val)
  stopifnot(is.numeric(y_train), is.numeric(y_val))
  stopifnot(nrow(X_train) == length(y_train))
  stopifnot(nrow(X_val)   == length(y_val))
  stopifnot(ncol(X_train) == ncol(X_val))


  lambda_seq <- config$models$ridge$lambda_seq
  if (is.null(lambda_seq) || length(lambda_seq) == 0) {
    stop("config$models$ridge$lambda_seq must be a non-empty numeric vector.")
  }

  cv_folds <- config$tuning$cv_folds
  t0 <- proc.time()

  # --- Scale features ---------------------------------------------------------
  scaled     <- scale_features_trainonly(X_train, X_val)
  X_train_sc <- scaled$X_train
  X_val_sc   <- scaled$X_val

  if (!is.null(cv_folds) && cv_folds > 0L) {
    # === CV-based tuning =====================================================
    foldid <- config$tuning$.foldid
    if (is.null(foldid)) {
      foldid <- sample(rep_len(seq_len(cv_folds), nrow(X_train_sc)))
    }
    cv_fit <- glmnet::cv.glmnet(X_train_sc, y_train, alpha = 0,
                                 lambda = lambda_seq, nfolds = cv_folds,
                                 foldid = foldid, standardize = FALSE)
    best_lambda <- cv_fit$lambda.min
    best_rmse   <- sqrt(cv_fit$cvm[cv_fit$lambda == best_lambda])
    tuning_details <- data.frame(lambda   = cv_fit$lambda,
                                  cv_rmse  = sqrt(cv_fit$cvm),
                                  stringsAsFactors = FALSE)
  } else {
    # === Validation-set tuning (default) ====================================
    fit_path <- glmnet::glmnet(X_train_sc, y_train, alpha = 0,
                                lambda = lambda_seq, standardize = FALSE)
    pred_mat   <- predict(fit_path, newx = X_val_sc, s = lambda_seq)
    val_rmses  <- apply(pred_mat, 2, function(preds) .rmse(y_val, preds))
    names(val_rmses) <- lambda_seq
    best_idx    <- which.min(val_rmses)
    best_lambda <- lambda_seq[best_idx]
    best_rmse   <- val_rmses[best_idx]
    tuning_details <- data.frame(lambda   = lambda_seq,
                                  val_rmse = val_rmses,
                                  stringsAsFactors = FALSE)
  }

  # --- Final model ------------------------------------------------------------
  final_model <- glmnet::glmnet(X_train_sc, y_train, alpha = 0,
                                lambda = best_lambda, standardize = FALSE)

  elapsed <- (proc.time() - t0)["elapsed"]

  list(
    model          = final_model,
    best_params    = list(alpha = 0, lambda = best_lambda),
    val_rmse       = best_rmse,
    scale_params   = scaled$scale_params,
    tuning_time    = as.numeric(elapsed),
    tuning_details = tuning_details
  )
}


#' Predict from a trained Ridge model
#'
#' @inheritParams predict_lasso
#' @export
predict_ridge <- function(trained_result, X_new) {

  X_new <- .ensure_matrix(X_new)

  sp <- trained_result$scale_params
  X_new_sc <- scale(X_new, center = sp$center, scale = sp$scale)

  preds <- predict(trained_result$model, newx = X_new_sc,
                   s = trained_result$best_params$lambda)
  as.numeric(preds)
}


# ============================================================================
# Internal: Iterative VIF filter for multicollinearity
# ============================================================================

#' Remove high-VIF features iteratively
#'
#' Drops the feature with the highest Variance Inflation Factor at each step
#' until all remaining features have VIF <= threshold, or only one feature
#' remains.  Standard diagnostic for OLS regression (Kutner et al. 2004,
#' Applied Linear Statistical Models; Kuhn & Johnson 2013, Ch. 3).
#'
#' @param X_train  Full training matrix (all columns).
#' @param y_train  Response vector.
#' @param sel_cols Character vector of currently selected column names.
#' @param all_names Character vector of all column names in X_train.
#' @param vif_threshold Numeric; features with VIF above this are removed.
#' @return Character vector of retained column names.
#' @keywords internal
.vif_filter <- function(X_train, y_train, sel_cols, all_names, vif_threshold) {

  current_cols <- sel_cols

  repeat {
    if (length(current_cols) <= 1) break

    sel_idx <- match(current_cols, all_names)
    df_vif  <- data.frame(y = y_train, X_train[, sel_idx, drop = FALSE])
    colnames(df_vif) <- c("y", current_cols)

    fit_vif <- tryCatch(lm(y ~ ., data = df_vif), error = function(e) NULL)
    if (is.null(fit_vif)) break

    vifs <- tryCatch(car::vif(fit_vif), error = function(e) NULL)
    if (is.null(vifs) || length(vifs) == 0) break
    if (max(vifs) <= vif_threshold) break

    # Drop the feature with the highest VIF (most collinear)
    worst <- names(which.max(vifs))
    current_cols <- setdiff(current_cols, worst)
  }

  current_cols
}


# ============================================================================
# OLS with correlation-based feature selection
# ============================================================================

#' Train an OLS regression model with univariate-correlation feature ranking
#'
#' Interpretable baseline with univariate correlation-based feature selection.
#'
#' Features are ranked by the absolute Pearson correlation with the response
#' computed on the training set.  The number of features (n) is tuned on the
#' validation set by evaluating n = 1, 2, ..., n_max as given by
#' \code{config$models$lm$n_features_seq}.  OLS is scale-invariant so no
#' scaling is applied.
#'
#' @inheritParams train_lasso
#' @param config  Expected entry: \code{config$models$lm$n_features_seq}
#'   (integer vector, e.g. \code{1:20}).
#' @return A list with the same components as \code{train_lasso()} plus
#'   \code{selected_features} (character vector of selected column names).
#' @export
train_lm <- function(X_train, y_train, X_val, y_val, config) {

  # --- Input validation -------------------------------------------------------
  X_train <- .ensure_matrix(X_train)
  X_val   <- .ensure_matrix(X_val)
  stopifnot(is.numeric(y_train), is.numeric(y_val))
  stopifnot(nrow(X_train) == length(y_train))
  stopifnot(nrow(X_val)   == length(y_val))
  stopifnot(ncol(X_train) == ncol(X_val))

  lm_cfg <- config$models$lm

  # Build n_features_seq from component parameters when not explicitly supplied.
  # Config sets n_features_seq = NULL by default, with n_features_min/max/by
  # providing the building blocks.
  n_features_seq <- lm_cfg$n_features_seq
  if (is.null(n_features_seq) || length(n_features_seq) == 0) {
    n_min <- lm_cfg$n_features_min %||% 5L
    n_max <- lm_cfg$n_features_max %||% 50L
    n_by  <- lm_cfg$n_features_by  %||% 5L
    n_max <- min(n_max, ncol(X_train))
    n_features_seq <- seq(n_min, n_max, by = n_by)
    if (length(n_features_seq) == 0) n_features_seq <- n_max
  }

  vif_threshold <- lm_cfg$vif_threshold   # NULL disables VIF filtering
  cv_folds <- config$tuning$cv_folds

  t0 <- proc.time()

  # --- Rank features by absolute correlation with y_train --------------------
  cors <- apply(X_train, 2, function(col) {
    # Guard against constant columns (sd = 0) or columns with NA sd
    col_sd <- sd(col, na.rm = TRUE)
    if (is.na(col_sd) || col_sd == 0) return(0)
    r <- cor(col, y_train, use = "complete.obs")
    if (is.na(r)) return(0)
    abs(r)
  })
  feature_order <- order(cors, decreasing = TRUE)
  all_names     <- colnames(X_train)
  if (is.null(all_names)) all_names <- paste0("V", seq_len(ncol(X_train)))

  # Cap n_features_seq at the number of available features
  n_features_seq <- n_features_seq[n_features_seq <= ncol(X_train)]
  if (length(n_features_seq) == 0) {
    n_features_seq <- ncol(X_train)
  }

  # --- Grid search over number of features -----------------------------------
  results <- data.frame(n_features  = integer(0),
                         n_after_vif = integer(0),
                         val_rmse    = numeric(0))

  # Build CV fold list once (shared across n_features grid)
  if (!is.null(cv_folds) && cv_folds > 0L) {
    foldid <- config$tuning$.foldid
    if (is.null(foldid)) {
      foldid <- sample(rep_len(seq_len(cv_folds), nrow(X_train)))
    }
    fold_list <- lapply(seq_len(cv_folds), function(k) which(foldid == k))
  }

  for (n_feat in n_features_seq) {
    sel_idx  <- feature_order[seq_len(n_feat)]
    sel_cols <- all_names[sel_idx]

    # Iterative VIF filtering: remove the most collinear feature one at a time
    # until all VIF <= threshold (Kutner et al. 2004).
    if (!is.null(vif_threshold) && length(sel_cols) > 1) {
      sel_cols <- .vif_filter(X_train, y_train, sel_cols, all_names,
                              vif_threshold)
      sel_idx  <- match(sel_cols, all_names)
    }

    if (length(sel_cols) == 0) next

    if (!is.null(cv_folds) && cv_folds > 0L) {
      # === CV-based tuning ===================================================
      cv_rmses <- numeric(cv_folds)
      cv_ok <- TRUE
      for (k in seq_len(cv_folds)) {
        fidx <- fold_list[[k]]
        df_tr <- data.frame(y = y_train[-fidx],
                             X_train[-fidx, sel_idx, drop = FALSE])
        colnames(df_tr) <- c("y", sel_cols)
        fit_k <- tryCatch(lm(y ~ ., data = df_tr), error = function(e) NULL)
        if (is.null(fit_k)) { cv_ok <- FALSE; break }
        df_vl <- data.frame(X_train[fidx, sel_idx, drop = FALSE])
        colnames(df_vl) <- sel_cols
        cv_rmses[k] <- .rmse(y_train[fidx], predict(fit_k, newdata = df_vl))
      }
      if (!cv_ok) next
      rmse_val <- mean(cv_rmses)
    } else {
      # === Validation-set tuning (default) ==================================
      df_train <- data.frame(y = y_train, X_train[, sel_idx, drop = FALSE])
      colnames(df_train) <- c("y", sel_cols)
      fit <- tryCatch(lm(y ~ ., data = df_train), error = function(e) NULL)
      if (is.null(fit)) next
      df_val <- data.frame(X_val[, sel_idx, drop = FALSE])
      colnames(df_val) <- sel_cols
      preds <- predict(fit, newdata = df_val)
      rmse_val <- .rmse(y_val, preds)
    }

    results <- rbind(results, data.frame(n_features  = n_feat,
                                          n_after_vif = length(sel_cols),
                                          val_rmse    = rmse_val))
  }

  if (nrow(results) == 0) {
    stop("LM: All candidate feature sets failed during tuning.")
  }

  best_row  <- which.min(results$val_rmse)
  best_n    <- results$n_features[best_row]
  best_rmse <- results$val_rmse[best_row]

  # --- Retrain final model with best n features -------------------------------
  sel_idx  <- feature_order[seq_len(best_n)]
  sel_cols <- all_names[sel_idx]

  if (!is.null(vif_threshold) && length(sel_cols) > 1) {
    sel_cols <- .vif_filter(X_train, y_train, sel_cols, all_names,
                            vif_threshold)
    sel_idx  <- match(sel_cols, all_names)
  }

  df_train <- data.frame(y = y_train, X_train[, sel_idx, drop = FALSE])
  colnames(df_train) <- c("y", sel_cols)
  final_model <- lm(y ~ ., data = df_train)

  elapsed <- (proc.time() - t0)["elapsed"]

  list(
    model             = final_model,
    best_params       = list(n_features = length(sel_cols),
                              n_features_input = best_n,
                              vif_threshold = vif_threshold),
    val_rmse          = best_rmse,
    scale_params      = NULL,        # OLS is scale-invariant
    tuning_time       = as.numeric(elapsed),
    tuning_details    = results,
    selected_features = sel_cols,
    feature_order     = all_names[feature_order]
  )
}


#' Predict from a trained OLS model
#'
#' @inheritParams predict_lasso
#' @export
predict_lm <- function(trained_result, X_new) {

  X_new <- .ensure_matrix(X_new)
  sel_cols <- trained_result$selected_features

  # Map column names so predict.lm can find them
  df_new <- data.frame(X_new[, match(sel_cols, colnames(X_new)), drop = FALSE])
  colnames(df_new) <- sel_cols

  as.numeric(predict(trained_result$model, newdata = df_new))
}


# ============================================================================
# PLS  (Partial Least Squares)
# ============================================================================

#' Train a Partial Least Squares regression model
#'
#' Partial Least Squares reduces dimensionality for correlated spectral
#' features (Wold et al. 2001).
#'
#' The number of latent components (\code{ncomp}) is tuned on the validation
#' set from 1 up to \code{min(config$models$pls$max_ncomp, ncol(X_train))}.
#' Features are scaled internally.
#'
#' @inheritParams train_lasso
#' @param config  Expected entry: \code{config$models$pls$max_ncomp}.
#' @return Same structure as \code{train_lasso()}.
#' @export
train_pls <- function(X_train, y_train, X_val, y_val, config) {

  # --- Input validation -------------------------------------------------------
  X_train <- .ensure_matrix(X_train)
  X_val   <- .ensure_matrix(X_val)
  stopifnot(is.numeric(y_train), is.numeric(y_val))
  stopifnot(nrow(X_train) == length(y_train))
  stopifnot(nrow(X_val)   == length(y_val))
  stopifnot(ncol(X_train) == ncol(X_val))

  max_ncomp <- config$models$pls$max_ncomp
  if (is.null(max_ncomp) || max_ncomp < 1) {
    stop("config$models$pls$max_ncomp must be a positive integer.")
  }

  cv_folds <- config$tuning$cv_folds
  t0 <- proc.time()

  # --- Scale features ---------------------------------------------------------
  scaled     <- scale_features_trainonly(X_train, X_val)
  X_train_sc <- scaled$X_train
  X_val_sc   <- scaled$X_val

  # --- Fit PLS with maximum ncomp, then evaluate each component count ---------
  ncomp_max <- min(max_ncomp, ncol(X_train_sc), nrow(X_train_sc) - 1)
  if (ncomp_max < 1) stop("Not enough observations or features for PLS.")

  df_train <- data.frame(y = y_train, X_train_sc)

  if (!is.null(cv_folds) && cv_folds > 0L) {
    # === CV-based tuning =====================================================
    fit_cv <- pls::plsr(y ~ ., data = df_train, ncomp = ncomp_max,
                        validation = "CV", segments = cv_folds, scale = FALSE)
    cv_rmsep <- pls::RMSEP(fit_cv, estimate = "CV")$val[1, 1, ]
    # First element is intercept-only; drop it
    cv_rmses <- cv_rmsep[-1]
    ncomp_seq <- seq_len(length(cv_rmses))
    best_ncomp <- ncomp_seq[which.min(cv_rmses)]
    best_rmse  <- cv_rmses[best_ncomp]
    tuning_details <- data.frame(ncomp    = ncomp_seq,
                                  cv_rmse  = cv_rmses,
                                  stringsAsFactors = FALSE)
  } else {
    # === Validation-set tuning (default) ====================================
    fit_full <- pls::plsr(y ~ ., data = df_train, ncomp = ncomp_max,
                          validation = "none", scale = FALSE)
    df_val <- data.frame(X_val_sc)
    ncomp_seq <- seq_len(ncomp_max)
    val_rmses <- numeric(ncomp_max)
    for (nc in ncomp_seq) {
      preds <- as.numeric(predict(fit_full, newdata = df_val, ncomp = nc))
      val_rmses[nc] <- .rmse(y_val, preds)
    }
    best_ncomp <- ncomp_seq[which.min(val_rmses)]
    best_rmse  <- val_rmses[best_ncomp]
    tuning_details <- data.frame(ncomp    = ncomp_seq,
                                  val_rmse = val_rmses,
                                  stringsAsFactors = FALSE)
  }

  # --- Retrain final model with best ncomp on full training data --------------
  final_model <- pls::plsr(y ~ ., data = df_train, ncomp = best_ncomp,
                           validation = "none", scale = FALSE)

  elapsed <- (proc.time() - t0)["elapsed"]

  list(
    model          = final_model,
    best_params    = list(ncomp = best_ncomp),
    val_rmse       = best_rmse,
    scale_params   = scaled$scale_params,
    tuning_time    = as.numeric(elapsed),
    tuning_details = tuning_details
  )
}


#' Predict from a trained PLS model
#'
#' @inheritParams predict_lasso
#' @export
predict_pls <- function(trained_result, X_new) {

  X_new <- .ensure_matrix(X_new)

  sp <- trained_result$scale_params
  X_new_sc <- scale(X_new, center = sp$center, scale = sp$scale)

  df_new <- data.frame(X_new_sc)
  preds  <- predict(trained_result$model, newdata = df_new,
                    ncomp = trained_result$best_params$ncomp)
  as.numeric(preds)
}


# ============================================================================
# Random Forest
# ============================================================================

#' Train a Random Forest regression model
#'
#' Random Forest: non-parametric ensemble of decision trees (Breiman 2001).
#'
#' No scaling is applied because tree-based methods are scale-invariant.
#' During tuning, \code{importance = FALSE} for speed; the final model is
#' refit with \code{importance = TRUE} to obtain permutation-based variable
#' importance (\%IncMSE).
#'
#' @inheritParams train_lasso
#' @param config  Expected entries under \code{config$models$rf}:
#'   \describe{
#'     \item{mtry_multipliers}{Numeric vector of multipliers applied to
#'       the regression default \code{floor(p/3)} (e.g. \code{c(0.5, 1.0, 1.5, 2.0)}).}
#'     \item{ntree_seq}{Integer vector of ntree values.}
#'     \item{nodesize_seq}{Integer vector of minimum node sizes.}
#'   }
#' @return Same structure as \code{train_lasso()} (with \code{scale_params = NULL}).
#' @export
train_rf <- function(X_train, y_train, X_val, y_val, config) {

  # --- Input validation -------------------------------------------------------
  X_train <- .ensure_matrix(X_train)
  X_val   <- .ensure_matrix(X_val)
  stopifnot(is.numeric(y_train), is.numeric(y_val))
  stopifnot(nrow(X_train) == length(y_train))
  stopifnot(nrow(X_val)   == length(y_val))
  stopifnot(ncol(X_train) == ncol(X_val))

  rf_cfg <- config$models$rf
  if (is.null(rf_cfg)) stop("config$models$rf must be defined.")

  mtry_mults  <- rf_cfg$mtry_multipliers  %||% c(0.5, 1.0, 1.5, 2.0)
  ntree_seq   <- rf_cfg$ntree_seq          %||% c(500)
  nodesize_seq <- rf_cfg$nodesize_seq      %||% c(5)

  p <- ncol(X_train)
  # Regression default: p/3 (Breiman 2001; Liaw & Wiener 2002).
  # sqrt(p) is the classification default — using it for regression
  # dramatically under-samples features (e.g. sqrt(200)=14 vs 200/3=67).
  mtry_base <- floor(p / 3)
  mtry_seq  <- unique(pmax(1, pmin(p, round(mtry_base * mtry_mults))))

  cv_folds <- config$tuning$cv_folds
  t0 <- proc.time()

  # --- Grid search (importance=FALSE for speed) -------------------------------
  grid <- expand.grid(mtry     = mtry_seq,
                      ntree    = ntree_seq,
                      nodesize = nodesize_seq,
                      stringsAsFactors = FALSE)
  grid$val_rmse <- NA_real_

  # Build CV fold list once
  if (!is.null(cv_folds) && cv_folds > 0L) {
    foldid <- config$tuning$.foldid
    if (is.null(foldid)) {
      foldid <- sample(rep_len(seq_len(cv_folds), nrow(X_train)))
    }
    fold_list <- lapply(seq_len(cv_folds), function(k) which(foldid == k))
  }

  for (i in seq_len(nrow(grid))) {
    if (!is.null(cv_folds) && cv_folds > 0L) {
      # === CV-based tuning ===================================================
      cv_rmses <- numeric(cv_folds)
      for (k in seq_len(cv_folds)) {
        fidx <- fold_list[[k]]
        fit_k <- randomForest::randomForest(
          x = X_train[-fidx, , drop = FALSE], y = y_train[-fidx],
          mtry = grid$mtry[i], ntree = grid$ntree[i],
          nodesize = grid$nodesize[i], importance = FALSE
        )
        cv_rmses[k] <- .rmse(y_train[fidx],
                              predict(fit_k, newdata = X_train[fidx, , drop = FALSE]))
      }
      grid$val_rmse[i] <- mean(cv_rmses)
    } else {
      # === Validation-set tuning (default) ==================================
      fit <- randomForest::randomForest(
        x          = X_train,
        y          = y_train,
        mtry       = grid$mtry[i],
        ntree      = grid$ntree[i],
        nodesize   = grid$nodesize[i],
        importance = FALSE
      )
      preds <- predict(fit, newdata = X_val)
      grid$val_rmse[i] <- .rmse(y_val, preds)
    }
  }

  best_row  <- which.min(grid$val_rmse)
  best_rmse <- grid$val_rmse[best_row]
  best_params <- list(mtry     = grid$mtry[best_row],
                      ntree    = grid$ntree[best_row],
                      nodesize = grid$nodesize[best_row])

  # --- Final model with importance = TRUE -------------------------------------
  final_model <- randomForest::randomForest(
    x          = X_train,
    y          = y_train,
    mtry       = best_params$mtry,
    ntree      = best_params$ntree,
    nodesize   = best_params$nodesize,
    importance = TRUE
  )

  elapsed <- (proc.time() - t0)["elapsed"]

  list(
    model          = final_model,
    best_params    = best_params,
    val_rmse       = best_rmse,
    scale_params   = NULL,
    tuning_time    = as.numeric(elapsed),
    tuning_details = grid
  )
}


#' Predict from a trained Random Forest model
#'
#' @inheritParams predict_lasso
#' @export
predict_rf <- function(trained_result, X_new) {

  X_new <- .ensure_matrix(X_new)
  as.numeric(predict(trained_result$model, newdata = X_new))
}


# ============================================================================
# XGBoost
# ============================================================================

#' Train an XGBoost regression model
#'
#' Gradient boosting with regularization (Chen & Guestrin 2016).  The
#' validation set is used for early stopping only.
#'
#' After identifying the best hyperparameters (with early stopping
#' determining the optimal \code{nrounds}), validation RMSE is computed from a
#' *fresh* prediction on the validation set, rather than relying on the
#' internal early-stopping metric.  This prevents information leakage from the
#' early-stopping watchlist into the hyperparameter-selection criterion.
#'
#' @inheritParams train_lasso
#' @param config  Expected entries under \code{config$models$xgboost}:
#'   \describe{
#'     \item{max_depth_seq}{Integer vector.}
#'     \item{eta_seq}{Numeric vector of learning rates.}
#'     \item{subsample_seq}{Numeric vector in (0, 1].}
#'     \item{colsample_bytree_seq}{Numeric vector in (0, 1].}
#'     \item{nrounds_max}{Maximum number of boosting rounds.}
#'     \item{early_stop}{Early-stopping patience (number of rounds).}
#'   }
#' @return Same structure as \code{train_lasso()} (with \code{scale_params = NULL}).
#' @export
train_xgboost <- function(X_train, y_train, X_val, y_val, config) {

  # --- Input validation -------------------------------------------------------
  X_train <- .ensure_matrix(X_train)

  xgb_cfg <- config$models$xgboost
  if (is.null(xgb_cfg)) stop("config$models$xgboost must be defined.")

  max_depth_seq        <- xgb_cfg$max_depth_seq        %||% c(3, 6, 9)
  eta_seq              <- xgb_cfg$eta_seq               %||% c(0.01, 0.05, 0.1)
  subsample_seq        <- xgb_cfg$subsample_seq         %||% c(0.8)
  colsample_bytree_seq <- xgb_cfg$colsample_bytree_seq %||% c(0.8)
  nrounds_max          <- xgb_cfg$nrounds_max           %||% 1000
  early_stop           <- xgb_cfg$early_stop            %||% 50

  t0 <- proc.time()

  # --- CV-based or validation-set tuning? ------------------------------------
  cv_folds <- config$tuning$cv_folds
  use_cv   <- !is.null(cv_folds) && cv_folds > 0L

  # --- Grid search ------------------------------------------------------------
  grid <- expand.grid(max_depth        = max_depth_seq,
                      eta              = eta_seq,
                      subsample        = subsample_seq,
                      colsample_bytree = colsample_bytree_seq,
                      stringsAsFactors = FALSE)
  grid$best_nrounds <- NA_integer_
  grid$val_rmse     <- NA_real_

  dtrain <- xgboost::xgb.DMatrix(data = X_train, label = y_train)

  if (use_cv) {
    # ---- CV-based tuning ------------------------------------------------------
    stopifnot(is.numeric(y_train), nrow(X_train) == length(y_train))

    # Get fold list from config (set by pipeline per rep) or create one
    fold_list <- config$tuning$.fold_list
    if (is.null(fold_list)) {
      foldid <- config$tuning$.foldid
      if (is.null(foldid)) foldid <- sample(rep_len(seq_len(cv_folds), nrow(X_train)))
      fold_list <- lapply(seq_len(cv_folds), function(k) which(foldid == k))
    }

    for (i in seq_len(nrow(grid))) {
      params <- list(
        objective        = "reg:squarederror",
        eval_metric      = "rmse",
        max_depth        = grid$max_depth[i],
        eta              = grid$eta[i],
        subsample        = grid$subsample[i],
        colsample_bytree = grid$colsample_bytree[i]
      )

      cv_result <- xgboost::xgb.cv(
        params                = params,
        data                  = dtrain,
        nrounds               = nrounds_max,
        folds                 = fold_list,
        early_stopping_rounds = early_stop,
        verbose               = 0
      )

      best_iter <- cv_result$best_iteration
      if (is.null(best_iter) || length(best_iter) == 0L || is.na(best_iter)) {
        best_iter <- nrow(cv_result$evaluation_log)
      }
      grid$best_nrounds[i] <- best_iter
      grid$val_rmse[i]     <- cv_result$evaluation_log$test_rmse_mean[best_iter]
    }

  } else {
    # ---- Validation-set tuning (default) ------------------------------------
    X_val <- .ensure_matrix(X_val)
    stopifnot(is.numeric(y_train), is.numeric(y_val))
    stopifnot(nrow(X_train) == length(y_train))
    stopifnot(nrow(X_val)   == length(y_val))
    stopifnot(ncol(X_train) == ncol(X_val))

    dval   <- xgboost::xgb.DMatrix(data = X_val, label = y_val)
    watchlist <- list(train = dtrain, val = dval)

    for (i in seq_len(nrow(grid))) {
      params <- list(
        objective        = "reg:squarederror",
        eval_metric      = "rmse",
        max_depth        = grid$max_depth[i],
        eta              = grid$eta[i],
        subsample        = grid$subsample[i],
        colsample_bytree = grid$colsample_bytree[i]
      )

      # Suppress per-iteration printing
      fit <- xgboost::xgb.train(
        params    = params,
        data      = dtrain,
        nrounds   = nrounds_max,
        watchlist = watchlist,
        early_stopping_rounds = early_stop,
        verbose   = 0
      )

      best_iter <- fit$best_iteration
      if (is.null(best_iter) || is.na(best_iter)) {
        best_iter <- fit$niter
        if (is.null(best_iter)) best_iter <- nrounds_max
      }
      grid$best_nrounds[i] <- best_iter

      preds_val <- predict(fit, newdata = dval)
      grid$val_rmse[i] <- .rmse(y_val, preds_val)
    }
  }

  best_row    <- which.min(grid$val_rmse)
  best_rmse   <- grid$val_rmse[best_row]
  best_params <- list(
    max_depth        = grid$max_depth[best_row],
    eta              = grid$eta[best_row],
    subsample        = grid$subsample[best_row],
    colsample_bytree = grid$colsample_bytree[best_row],
    nrounds          = grid$best_nrounds[best_row]
  )

  # --- Retrain final model with best params on full training data -------------
  final_params <- list(
    objective        = "reg:squarederror",
    eval_metric      = "rmse",
    max_depth        = best_params$max_depth,
    eta              = best_params$eta,
    subsample        = best_params$subsample,
    colsample_bytree = best_params$colsample_bytree
  )

  final_model <- xgboost::xgb.train(
    params    = final_params,
    data      = dtrain,
    nrounds   = best_params$nrounds,
    watchlist = list(train = dtrain),
    verbose   = 0
  )

  elapsed <- (proc.time() - t0)["elapsed"]

  list(
    model          = final_model,
    best_params    = best_params,
    val_rmse       = best_rmse,
    scale_params   = NULL,
    tuning_time    = as.numeric(elapsed),
    tuning_details = grid
  )
}


#' Predict from a trained XGBoost model
#'
#' @inheritParams predict_lasso
#' @export
predict_xgboost <- function(trained_result, X_new) {

  X_new <- .ensure_matrix(X_new)
  dmat  <- xgboost::xgb.DMatrix(data = X_new)

  # Final model is trained with exact nrounds (no early stopping),
  # so predict() uses all trees by default.
  preds <- predict(trained_result$model, newdata = dmat)
  as.numeric(preds)
}


# ============================================================================
# SVM  (RBF kernel)
# ============================================================================

#' Train a Support Vector Machine with RBF kernel
#'
#' SVM with RBF kernel requires scaled features; unscaled features lead to
#' gamma domination by high-variance features (Vapnik 1995).
#'
#' Scaling is performed internally so the gamma hyperparameter is
#' interpretable relative to the normalized feature space.
#'
#' @inheritParams train_lasso
#' @param config  Expected entries under \code{config$models$svm}:
#'   \describe{
#'     \item{C_seq}{Numeric vector of cost values.}
#'     \item{gamma_seq}{Numeric vector of gamma values.}
#'   }
#' @return Same structure as \code{train_lasso()}.
#' @export
train_svm <- function(X_train, y_train, X_val, y_val, config) {

  # --- Input validation -------------------------------------------------------
  X_train <- .ensure_matrix(X_train)
  stopifnot(is.numeric(y_train), nrow(X_train) == length(y_train))

  svm_cfg <- config$models$svm
  if (is.null(svm_cfg)) stop("config$models$svm must be defined.")

  C_seq     <- svm_cfg$C_seq     %||% 10^seq(-2, 3, by = 1)
  gamma_seq <- svm_cfg$gamma_seq %||% 10^seq(-4, 0, by = 1)

  t0 <- proc.time()

  # --- CV-based or validation-set tuning? ------------------------------------
  cv_folds <- config$tuning$cv_folds
  use_cv   <- !is.null(cv_folds) && cv_folds > 0L

  # --- Grid search over C and gamma ------------------------------------------
  grid <- expand.grid(C     = C_seq,
                      gamma = gamma_seq,
                      stringsAsFactors = FALSE)
  grid$val_rmse <- NA_real_

  if (use_cv) {
    # ---- CV-based tuning ------------------------------------------------------
    # Scale full training set (parameters used for final model)
    scaled     <- scale_features_trainonly(X_train)
    X_train_sc <- scaled$X_train

    # Get fold assignments
    foldid <- config$tuning$.foldid
    if (is.null(foldid)) foldid <- sample(rep_len(seq_len(cv_folds), nrow(X_train)))
    fold_list <- lapply(seq_len(cv_folds), function(k) which(foldid == k))

    for (i in seq_len(nrow(grid))) {
      cv_rmses <- numeric(length(fold_list))

      for (k in seq_along(fold_list)) {
        val_idx   <- fold_list[[k]]
        train_idx <- setdiff(seq_len(nrow(X_train)), val_idx)

        # Scale per fold: fit on fold-train, apply to fold-val
        fold_scaled    <- scale_features_trainonly(X_train[train_idx, , drop = FALSE],
                                                   X_train[val_idx, , drop = FALSE])
        fold_train_sc  <- fold_scaled$X_train
        fold_val_sc    <- fold_scaled$X_val

        fit <- e1071::svm(
          x       = fold_train_sc,
          y       = y_train[train_idx],
          kernel  = "radial",
          type    = "eps-regression",
          cost    = grid$C[i],
          gamma   = grid$gamma[i],
          scale   = FALSE
        )
        preds <- predict(fit, newdata = fold_val_sc)
        cv_rmses[k] <- .rmse(y_train[val_idx], preds)
      }

      grid$val_rmse[i] <- mean(cv_rmses)
    }

  } else {
    # ---- Validation-set tuning (default) ------------------------------------
    X_val <- .ensure_matrix(X_val)
    stopifnot(is.numeric(y_val))
    stopifnot(nrow(X_val) == length(y_val))
    stopifnot(ncol(X_train) == ncol(X_val))

    # Scale features: fit on train, apply to val
    scaled     <- scale_features_trainonly(X_train, X_val)
    X_train_sc <- scaled$X_train
    X_val_sc   <- scaled$X_val

    for (i in seq_len(nrow(grid))) {
      fit <- e1071::svm(
        x       = X_train_sc,
        y       = y_train,
        kernel  = "radial",
        type    = "eps-regression",
        cost    = grid$C[i],
        gamma   = grid$gamma[i],
        scale   = FALSE   # we already scaled
      )
      preds <- predict(fit, newdata = X_val_sc)
      grid$val_rmse[i] <- .rmse(y_val, preds)
    }

    X_train_sc <- scaled$X_train
  }

  best_row  <- which.min(grid$val_rmse)
  best_rmse <- grid$val_rmse[best_row]
  best_params <- list(C     = grid$C[best_row],
                      gamma = grid$gamma[best_row])

  # --- Retrain final model with best params on full (scaled) training data ----
  if (use_cv) {
    # scaled was computed on full X_train above
  } else {
    # scaled$X_train already set
  }

  final_model <- e1071::svm(
    x       = X_train_sc,
    y       = y_train,
    kernel  = "radial",
    type    = "eps-regression",
    cost    = best_params$C,
    gamma   = best_params$gamma,
    scale   = FALSE
  )

  elapsed <- (proc.time() - t0)["elapsed"]

  list(
    model          = final_model,
    best_params    = best_params,
    val_rmse       = best_rmse,
    scale_params   = scaled$scale_params,
    tuning_time    = as.numeric(elapsed),
    tuning_details = grid
  )
}


#' Predict from a trained SVM model
#'
#' @inheritParams predict_lasso
#' @export
predict_svm <- function(trained_result, X_new) {

  X_new <- .ensure_matrix(X_new)

  sp <- trained_result$scale_params
  X_new_sc <- scale(X_new, center = sp$center, scale = sp$scale)

  as.numeric(predict(trained_result$model, newdata = X_new_sc))
}


# ============================================================================
# Unified predict dispatcher
# ============================================================================

#' Predict from any trained model using the appropriate predict function
#'
#' Dispatches to the correct \code{predict_MODEL()} function based on
#' \code{model_name}.  Scaling is handled internally by the per-model
#' predict function when \code{trained_result$scale_params} is non-NULL.
#'
#' @param trained_result  List returned by any \code{train_MODEL()} function.
#' @param X_new  Numeric matrix of new observations (n x p).
#' @param model_name  Character string: one of \code{"lasso"}, \code{"ridge"},
#'   \code{"lm"}, \code{"pls"}, \code{"rf"}, \code{"xgboost"}, \code{"svm"}.
#' @return Numeric prediction vector of length \code{nrow(X_new)}.
#' @export
predict_model <- function(trained_result, X_new, model_name) {

  if (is.null(trained_result) || is.null(trained_result$model)) {
    stop("trained_result is NULL or does not contain a model object.")
  }

  X_new <- .ensure_matrix(X_new)

  pred_fn <- switch(
    tolower(model_name),
    lasso   = predict_lasso,
    ridge   = predict_ridge,
    lm      = predict_lm,
    pls     = predict_pls,
    rf      = predict_rf,
    xgboost = predict_xgboost,
    svm     = predict_svm,
    stop("Unknown model_name: '", model_name, "'. ",
         "Must be one of: lasso, ridge, lm, pls, rf, xgboost, svm.")
  )

  preds <- pred_fn(trained_result, X_new)

  # Final safety check
  if (!is.numeric(preds) || length(preds) != nrow(X_new)) {
    stop("Prediction from '", model_name, "' returned unexpected output: ",
         "expected numeric vector of length ", nrow(X_new), ".")
  }

  preds
}


# ============================================================================
# Train all models
# ============================================================================

#' Train the models and collect results
#'
#' Iterates over the models in config$models$model_names (all seven when
#' NULL), trains each on (X_train, y_train),
#' selects hyperparameters using (X_val, y_val), then generates predictions on
#' (X_test, y_test) and computes test-set metrics.
#'
#' Each model is wrapped in \code{tryCatch}: failures are logged (not silent)
#' and the failing model is skipped in the returned results.
#'
#' @param X_train  Numeric matrix of training predictors (n_train x p).
#' @param y_train  Numeric vector of training responses.
#' @param X_val    Numeric matrix of validation predictors (n_val x p).
#' @param y_val    Numeric vector of validation responses.
#' @param X_test   Numeric matrix of test predictors (n_test x p).
#' @param y_test   Numeric vector of test responses.
#' @param feature_names  Character vector of length p (column names for X).
#' @param config   Full pipeline configuration list.
#' @param log_file Character path to log file, or NULL.
#' @return A named list where each element is the model name and contains:
#'   \describe{
#'     \item{trained}{List returned by \code{train_MODEL()}.}
#'     \item{test_preds}{Numeric prediction vector on the test set.}
#'     \item{test_metrics}{Named list of test-set metrics from
#'       \code{calc_all_metrics()}.}
#'   }
#'   Models that failed are represented as \code{NULL} with a warning.
#' @export
train_all_models <- function(X_train, y_train, X_val, y_val,
                             X_test, y_test, feature_names,
                             config, log_file = NULL) {

  # --- Input validation -------------------------------------------------------
  X_train <- .ensure_matrix(X_train)
  X_val   <- .ensure_matrix(X_val)
  X_test  <- .ensure_matrix(X_test)
  stopifnot(is.numeric(y_train), is.numeric(y_val), is.numeric(y_test))
  stopifnot(nrow(X_train) == length(y_train))
  stopifnot(nrow(X_val)   == length(y_val))
  stopifnot(nrow(X_test)  == length(y_test))
  stopifnot(ncol(X_train) == ncol(X_val), ncol(X_val) == ncol(X_test))

  # Assign column names if not present
  if (is.null(colnames(X_train))) {
    if (!is.null(feature_names) && length(feature_names) == ncol(X_train)) {
      colnames(X_train) <- feature_names
      colnames(X_val)   <- feature_names
      colnames(X_test)  <- feature_names
    } else {
      generic_names <- paste0("V", seq_len(ncol(X_train)))
      colnames(X_train) <- generic_names
      colnames(X_val)   <- generic_names
      colnames(X_test)  <- generic_names
    }
  }

  model_names <- config$models$model_names %||%
    c("lasso", "ridge", "lm", "pls", "rf", "xgboost", "svm")

  train_fns <- list(
    lasso   = train_lasso,
    ridge   = train_ridge,
    lm      = train_lm,
    pls     = train_pls,
    rf      = train_rf,
    xgboost = train_xgboost,
    svm     = train_svm
  )

  results <- setNames(vector("list", length(model_names)), model_names)

  for (m in model_names) {
    .log_msg(paste0("Training model: ", toupper(m), " ..."), log_file)

    result <- tryCatch({

      # Train
      trained <- train_fns[[m]](X_train, y_train, X_val, y_val, config)

      .log_msg(paste0("  ", toupper(m), " trained. Val RMSE = ",
                       round(trained$val_rmse, 4),
                       " | Best params: ",
                       paste(names(trained$best_params),
                             trained$best_params, sep = "=", collapse = ", "),
                       " | Time: ", round(trained$tuning_time, 1), "s"),
               log_file)

      # Predict on test set
      test_preds <- predict_model(trained, X_test, m)

      # Compute test metrics (calc_all_metrics from utils_metrics.R)
      test_metrics <- calc_all_metrics(y_test, test_preds)

      .log_msg(paste0("  ", toupper(m), " test RMSE = ",
                       round(test_metrics$RMSE, 4)), log_file)

      list(
        trained      = trained,
        test_preds   = test_preds,
        test_metrics = test_metrics
      )

    }, error = function(e) {
      err_msg <- paste0("ERROR training ", toupper(m), ": ", conditionMessage(e))
      .log_msg(err_msg, log_file)
      warning(err_msg, call. = FALSE)
      NULL
    })

    results[[m]] <- result
  }

  # Summary
  n_success <- sum(!vapply(results, is.null, logical(1)))
  .log_msg(paste0("Model training complete: ", n_success, "/",
                   length(model_names), " models succeeded."), log_file)

  results
}
