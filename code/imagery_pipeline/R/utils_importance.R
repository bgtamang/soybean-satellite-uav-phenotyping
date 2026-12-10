###############################################################################
## utils_importance.R
## ---------------------------------------------------------------------------
## Soybean Remote Sensing Pipeline -- Feature Importance Extraction
##
## Provides a unified interface for extracting, normalizing, and aggregating
## feature importance scores across all seven model types in the pipeline.
##
## Each model family has a dedicated `get_importance_MODEL()` function that
## returns a named numeric vector of raw (un-normalized) importance scores
## over ALL features (features not used by a model receive 0).
##
## The `get_importance()` dispatcher calls the appropriate extractor and
## scales the scores to [0, 1] by dividing by the largest score.
##
## Dependencies (assumed sourced by the caller, NOT sourced here):
##   - utils_preprocessing.R   (scale_features_trainonly, via utils_models.R)
##   - utils_metrics.R         (calc_all_metrics, for SVM permutation importance)
##   - utils_models.R          (predict_model, for SVM permutation importance)
##
## Required CRAN packages: glmnet, pls, randomForest, xgboost, e1071
###############################################################################


# ============================================================================
# Internal helpers
# ============================================================================

#' Internal RMSE calculation (avoids dependency on utils_metrics.R for a
#' simple, self-contained computation).
#' @keywords internal
.imp_rmse <- function(actual, predicted) {
  sqrt(mean((actual - predicted)^2))
}


#' Ensure a named numeric vector covers all feature names, filling missing
#' features with zero.
#'
#' @param imp  Named numeric vector (possibly a subset of features).
#' @param feature_names  Character vector of ALL feature names.
#' @return Named numeric vector of length \code{length(feature_names)},
#'   ordered to match \code{feature_names}.
#' @keywords internal
.align_importance <- function(imp, feature_names) {

  out <- setNames(rep(0, length(feature_names)), feature_names)
  common <- intersect(names(imp), feature_names)
  if (length(common) > 0) {
    out[common] <- imp[common]
  }
  out
}


# ============================================================================
# LASSO importance
# ============================================================================

#' Extract feature importance from a trained LASSO model
#'
#' Importance is defined as the absolute value of the regression coefficients
#' at the best lambda.  Features zeroed out by L1 regularization receive an
#' importance of exactly zero, reflecting LASSO's built-in feature selection.
#'
#' @param model  A \code{glmnet} model object (from \code{train_lasso()$model}).
#' @param feature_names  Character vector of ALL feature names (length p).
#' @return Named numeric vector of length p with absolute coefficient values.
#' @export
get_importance_lasso <- function(model, feature_names) {

  if (is.null(model)) stop("LASSO model is NULL.")

  # Extract coefficients at the stored lambda (the model was fit with a single

  # lambda, so s=NULL extracts it; but we use the model's lambda explicitly).
  coefs <- as.matrix(coef(model, s = model$lambda))

  # Remove intercept (first row)
  coefs <- coefs[-1, , drop = TRUE]

  imp <- setNames(abs(as.numeric(coefs)), names(coefs))
  .align_importance(imp, feature_names)
}


# ============================================================================
# Ridge importance
# ============================================================================

#' Extract feature importance from a trained Ridge model
#'
#' Importance is the absolute value of the regression coefficients at the best
#' lambda.  Unlike LASSO, Ridge does not zero out coefficients, so all features
#' contribute.
#'
#' @inheritParams get_importance_lasso
#' @return Named numeric vector of length p with absolute coefficient values.
#' @export
get_importance_ridge <- function(model, feature_names) {

  if (is.null(model)) stop("Ridge model is NULL.")

  coefs <- as.matrix(coef(model, s = model$lambda))
  coefs <- coefs[-1, , drop = TRUE]

  imp <- setNames(abs(as.numeric(coefs)), names(coefs))
  .align_importance(imp, feature_names)
}


# ============================================================================
# OLS (linear model) importance
# ============================================================================

#' Extract feature importance from a trained OLS model
#'
#' Importance is defined as the absolute value of the standardized regression
#' coefficients (beta_j * sd(X_j) / sd(y)).  Standardizing puts all
#' coefficients on a common scale so their magnitudes are directly comparable.
#' Features not selected by the correlation-based filter receive importance 0.
#'
#' @param model  An \code{lm} object (from \code{train_lm()$model}).
#' @param feature_names  Character vector of ALL feature names (length p).
#' @return Named numeric vector of length p.
#' @export
get_importance_lm <- function(model, feature_names) {

  if (is.null(model)) stop("Linear model is NULL.")

  # Raw coefficients (excluding intercept)
  coefs <- coef(model)
  coefs <- coefs[names(coefs) != "(Intercept)"]

  # Standardize: multiply each coef by sd(X_j) / sd(y)
  # We recover sd(X_j) and sd(y) from the model's data
  mf <- model.frame(model)
  y  <- mf[, 1]
  sd_y <- sd(y)
  if (sd_y == 0) sd_y <- 1  # degenerate case guard

  std_coefs <- numeric(length(coefs))
  names(std_coefs) <- names(coefs)

  for (nm in names(coefs)) {
    if (nm %in% names(mf)) {
      sd_x <- sd(mf[[nm]])
      if (sd_x == 0) sd_x <- 1
      std_coefs[nm] <- abs(coefs[nm]) * sd_x / sd_y
    } else {
      std_coefs[nm] <- abs(coefs[nm])
    }
  }

  .align_importance(std_coefs, feature_names)
}


# ============================================================================
# PLS importance  (VIP scores)
# ============================================================================

#' Extract VIP scores from a trained PLS model
#'
#' Variable Importance in Projection (VIP) scores quantify each predictor's
#' contribution to the PLS model across all retained components, weighted by
#' the variance explained by each component.  The formula follows Chong & Jun
#' (2005): VIP_j = sqrt(p * sum_a[ w_{ja}^2 * SSY_a ] / sum_a[ SSY_a ]),
#' where w_{ja} is the loading weight for variable j on component a, and SSY_a
#' is the explained sum of squares for component a.
#'
#' @param model  A \code{mvr} (plsr) object (from \code{train_pls()$model}).
#' @param feature_names  Character vector of ALL feature names (length p).
#' @return Named numeric vector of length p with VIP scores.
#' @export
get_importance_pls <- function(model, feature_names) {

  if (is.null(model)) stop("PLS model is NULL.")

  # Number of components and predictors in the fitted model
  ncomp <- model$ncomp
  p     <- nrow(model$loading.weights)

  # Loading weights: p x ncomp matrix
  W <- model$loading.weights

  # Compute variance explained by each component (SSY_a)
  # We use the total sum of squares of the response explained by each
  # successive component.
  # model$Yloadings gives the y-loading (Q) for each component.
  # model$scores gives the X-scores (T) for each component.
  # SSY_a = (t_a' t_a) * q_a^2
  TT <- model$scores                # n x ncomp
  Q  <- model$Yloadings             # ncomp x 1 (or ncomp x nresp)

  # Coerce Q to a plain numeric vector: Yloadings may be a matrix (ncomp x 1)
  # or a named vector depending on the pls package version and whether the
  # response is univariate.  drop() handles both cases safely.
  Q_vec <- as.numeric(drop(Q))

  SSY <- numeric(ncomp)
  for (a in seq_len(ncomp)) {
    t_a <- TT[, a]
    q_a <- Q_vec[a]
    SSY[a] <- sum(t_a^2) * q_a^2
  }

  total_SSY <- sum(SSY)
  if (total_SSY == 0) {
    # Degenerate model: return uniform importance
    imp <- setNames(rep(1, p), rownames(W))
    return(.align_importance(imp, feature_names))
  }

  # VIP_j = sqrt( p * sum_a[ w_{ja}^2 * SSY_a ] / total_SSY )
  vip <- numeric(p)
  for (j in seq_len(p)) {
    vip[j] <- sqrt(p * sum(W[j, ]^2 * SSY) / total_SSY)
  }
  names(vip) <- rownames(W)

  .align_importance(vip, feature_names)
}


# ============================================================================
# Random Forest importance
# ============================================================================

#' Extract permutation importance from a trained Random Forest model
#'
#' Uses \%IncMSE (percentage increase in MSE when the feature is permuted),
#' which is the standard permutation-based importance metric for regression
#' Random Forests (Breiman 2001).  Requires the model to have been trained
#' with \code{importance = TRUE}.
#'
#' @param model  A \code{randomForest} object trained with
#'   \code{importance = TRUE}.
#' @param feature_names  Character vector of ALL feature names (length p).
#' @return Named numeric vector of length p.
#' @export
get_importance_rf <- function(model, feature_names) {

  if (is.null(model)) stop("Random Forest model is NULL.")

  # importance() returns a matrix; %IncMSE is the first column for regression
  imp_mat <- randomForest::importance(model)

  if (!"%IncMSE" %in% colnames(imp_mat)) {
    stop("Random Forest model was not trained with importance = TRUE. ",
         "Cannot extract %IncMSE importance.")
  }

  imp <- imp_mat[, "%IncMSE"]

  # %IncMSE can be negative (feature adds noise). We take the raw values
  # (including negatives) so normalization in normalize_importance() can handle
  # them. However, for consistency with other methods that use absolute values,
  # we floor negatives at 0.
  imp <- pmax(imp, 0)

  .align_importance(imp, feature_names)
}


# ============================================================================
# XGBoost importance
# ============================================================================

#' Extract gain-based feature importance from a trained XGBoost model
#'
#' Uses \code{xgb.importance()} to compute gain-based importance, which
#' measures the average improvement in the loss function brought by splits
#' on each feature (Chen & Guestrin 2016).
#'
#' @param model  An \code{xgb.Booster} object.
#' @param feature_names  Character vector of ALL feature names (length p).
#' @return Named numeric vector of length p.
#' @export
get_importance_xgboost <- function(model, feature_names) {

  if (is.null(model)) stop("XGBoost model is NULL.")

  imp_dt <- xgboost::xgb.importance(model = model)

  if (is.null(imp_dt) || nrow(imp_dt) == 0) {
    # Degenerate model (e.g. a single stump or no splits)
    warning("XGBoost importance table is empty. Returning all zeros.")
    return(setNames(rep(0, length(feature_names)), feature_names))
  }

  # imp_dt is a data.table with columns: Feature, Gain, Cover, Frequency
  imp <- setNames(imp_dt$Gain, imp_dt$Feature)

  .align_importance(imp, feature_names)
}


# ============================================================================
# SVM importance  (Permutation-based)
# ============================================================================

#' Extract permutation importance from a trained SVM model
#'
#' SVM-RBF has no native feature importance.  Permutation importance measures
#' the increase in prediction error when a feature is randomly shuffled
#' (Fisher et al. 2019).
#'
#' For each feature j, the column in X_test is randomly permuted
#' \code{n_permutations} times.  The increase in RMSE relative to the baseline
#' (unpermuted) RMSE is recorded.  The mean increase across permutations is
#' the importance score for feature j.  A feature with no predictive value
#' will show an increase near zero.
#'
#' @param model  An \code{svm} object (from \code{train_svm()$model}).
#' @param X_train  Numeric matrix of training predictors (used only for
#'   reference; not modified).
#' @param y_train  Numeric vector of training responses (unused here but
#'   present for API consistency).
#' @param X_test  Numeric matrix of test predictors on which permutation
#'   importance is evaluated.
#' @param y_test  Numeric vector of test responses.
#' @param feature_names  Character vector of ALL feature names.
#' @param config  Pipeline config.  Expected entry:
#'   \code{config$importance$n_permutations} (default 50).
#' @return Named numeric vector of length p with permutation importance.
#' @export
get_importance_svm <- function(model, X_train, y_train, X_test, y_test,
                               feature_names, config) {

  if (is.null(model)) stop("SVM model is NULL.")

  n_permutations <- config$importance$n_permutations %||% 50L
  if (n_permutations < 1) {
    stop("config$importance$n_permutations must be >= 1.")
  }

  # Ensure matrices
  if (is.data.frame(X_test))  X_test  <- as.matrix(X_test)
  if (!is.matrix(X_test))     X_test  <- matrix(X_test, ncol = 1)
  storage.mode(X_test) <- "double"

  n <- nrow(X_test)
  p <- ncol(X_test)

  # Baseline prediction and RMSE
  # NOTE: The SVM model was trained on scaled data, so X_test here should
  # already be appropriately handled by the caller.  This function receives
  # the model directly (already fit on scaled data) and X_test that has been
  # scaled using the saved scale_params PRIOR to calling this function.
  # The dispatcher (get_importance) handles this scaling.
  baseline_preds <- as.numeric(predict(model, newdata = X_test))
  baseline_rmse  <- .imp_rmse(y_test, baseline_preds)

  importance <- numeric(p)
  names(importance) <- if (!is.null(colnames(X_test))) {
    colnames(X_test)
  } else {
    feature_names[seq_len(p)]
  }

  for (j in seq_len(p)) {
    rmse_increases <- numeric(n_permutations)

    for (perm in seq_len(n_permutations)) {
      X_permuted <- X_test
      X_permuted[, j] <- X_test[sample(n), j]

      perm_preds <- as.numeric(predict(model, newdata = X_permuted))
      perm_rmse  <- .imp_rmse(y_test, perm_preds)

      # Importance = increase in RMSE due to permutation
      rmse_increases[perm] <- perm_rmse - baseline_rmse
    }

    # Mean increase across permutation replicates
    importance[j] <- mean(rmse_increases)
  }

  # Floor at zero: a negative increase means permutation accidentally helped,
  # which is noise.
  importance <- pmax(importance, 0)

  .align_importance(importance, feature_names)
}


# ============================================================================
# Normalization
# ============================================================================

#' Normalize an importance vector to [0, 1]
#'
#' Divides by the maximum value so the most important feature gets
#' importance 1.0.  Handles the degenerate case where all values are zero
#' (returns a vector of zeros rather than NaN).
#'
#' @param imp_vector  Named numeric vector of raw importance scores.
#' @return Named numeric vector scaled to [0, 1].
#' @export
normalize_importance <- function(imp_vector) {

  if (!is.numeric(imp_vector)) {
    stop("imp_vector must be a numeric vector.")
  }
  if (length(imp_vector) == 0) {
    return(numeric(0))
  }

  max_val <- max(imp_vector, na.rm = TRUE)

  if (is.na(max_val) || max_val == 0) {
    # All zeros or all NA: return zeros (not NaN)
    imp_vector[!is.na(imp_vector)] <- 0
    imp_vector[is.na(imp_vector)]  <- 0
    return(imp_vector)
  }

  imp_vector / max_val
}


# ============================================================================
# Unified dispatcher
# ============================================================================

#' Extract normalized feature importance from any trained model
#'
#' Dispatches to the appropriate \code{get_importance_MODEL()} function and
#' normalizes the result to [0, 1].  For SVM, the test data must be provided
#' for permutation importance.
#'
#' @param model_name  Character string: one of \code{"lasso"}, \code{"ridge"},
#'   \code{"lm"}, \code{"pls"}, \code{"rf"}, \code{"xgboost"}, \code{"svm"}.
#' @param trained_result  List returned by \code{train_MODEL()} (contains
#'   \code{$model} and optionally \code{$scale_params}).
#' @param X_train  Numeric matrix (needed for SVM; can be NULL otherwise).
#' @param y_train  Numeric vector (needed for SVM; can be NULL otherwise).
#' @param X_test  Numeric matrix (needed for SVM; can be NULL otherwise).
#' @param y_test  Numeric vector (needed for SVM; can be NULL otherwise).
#' @param feature_names  Character vector of ALL feature names (length p).
#' @param config  Pipeline configuration list.
#' @return Named numeric vector of length p, normalized to [0, 1].
#' @export
get_importance <- function(model_name, trained_result,
                           X_train = NULL, y_train = NULL,
                           X_test = NULL, y_test = NULL,
                           feature_names, config = NULL) {

  if (is.null(trained_result) || is.null(trained_result$model)) {
    stop("trained_result is NULL or does not contain a model object.")
  }
  if (is.null(feature_names) || length(feature_names) == 0) {
    stop("feature_names must be a non-empty character vector.")
  }

  model <- trained_result$model
  mn    <- tolower(model_name)

  raw_imp <- switch(
    mn,

    lasso = get_importance_lasso(model, feature_names),

    ridge = get_importance_ridge(model, feature_names),

    lm = get_importance_lm(model, feature_names),

    pls = get_importance_pls(model, feature_names),

    rf = get_importance_rf(model, feature_names),

    xgboost = get_importance_xgboost(model, feature_names),

    svm = {
      # SVM requires test data for permutation importance
      if (is.null(X_test) || is.null(y_test)) {
        stop("SVM importance requires X_test and y_test for permutation ",
             "importance (Fisher et al. 2019).")
      }

      # Apply saved scaling to X_test before permutation importance,
      # because the SVM model was trained on scaled features.
      sp <- trained_result$scale_params
      if (!is.null(sp)) {
        X_test_sc <- scale(as.matrix(X_test),
                           center = sp$center,
                           scale  = sp$scale)
      } else {
        X_test_sc <- as.matrix(X_test)
      }

      get_importance_svm(model, X_train, y_train, X_test_sc, y_test,
                         feature_names, config %||% list())
    },

    stop("Unknown model_name: '", model_name, "'. ",
         "Must be one of: lasso, ridge, lm, pls, rf, xgboost, svm.")
  )

  # Normalize to [0, 1]
  normalize_importance(raw_imp)
}


# ============================================================================
# Aggregation across repetitions
# ============================================================================

#' Aggregate feature importance across multiple experimental repetitions
#'
#' Computes summary statistics (mean, standard deviation, median, and
#' count of non-zero occurrences) for each feature across a list of
#' per-repetition importance vectors.  This shows how stable the feature
#' rankings are across the repeated (Monte Carlo) train/val/test splits.
#'
#' @param imp_list  A list of named numeric vectors, one per repetition.
#'   Each vector must cover all \code{feature_names} (the output of
#'   \code{get_importance()} satisfies this).
#' @param feature_names  Character vector of ALL feature names (length p).
#' @return A \code{data.frame} with columns:
#'   \describe{
#'     \item{feature}{Feature name (character).}
#'     \item{mean}{Mean importance across repetitions.}
#'     \item{sd}{Standard deviation of importance across repetitions.}
#'     \item{median}{Median importance across repetitions.}
#'     \item{n_nonzero}{Integer count of repetitions where importance > 0.}
#'   }
#'   Rows are ordered by descending mean importance.
#' @export
aggregate_importance_across_reps <- function(imp_list, feature_names) {

  # --- Input validation -------------------------------------------------------
  if (!is.list(imp_list) || length(imp_list) == 0) {
    stop("imp_list must be a non-empty list of named numeric vectors.")
  }
  if (is.null(feature_names) || length(feature_names) == 0) {
    stop("feature_names must be a non-empty character vector.")
  }

  n_reps <- length(imp_list)

  # Build a matrix: features x repetitions
  imp_mat <- matrix(NA_real_, nrow = length(feature_names), ncol = n_reps,
                    dimnames = list(feature_names, NULL))

  for (r in seq_len(n_reps)) {
    vec <- imp_list[[r]]
    if (is.null(vec)) {
      warning("Repetition ", r, " has NULL importance. Filling with NA.")
      next
    }
    if (!is.numeric(vec)) {
      warning("Repetition ", r, " importance is not numeric. Filling with NA.")
      next
    }

    # Align to feature_names (handles potential reordering or subsetting)
    for (f in feature_names) {
      if (f %in% names(vec)) {
        imp_mat[f, r] <- vec[f]
      } else {
        imp_mat[f, r] <- 0
      }
    }
  }

  # Compute summary statistics per feature (ignoring NA reps)
  result <- data.frame(
    feature   = feature_names,
    mean      = apply(imp_mat, 1, mean, na.rm = TRUE),
    sd        = apply(imp_mat, 1, sd,   na.rm = TRUE),
    median    = apply(imp_mat, 1, median, na.rm = TRUE),
    n_nonzero = apply(imp_mat, 1, function(x) sum(x > 0, na.rm = TRUE)),
    stringsAsFactors = FALSE
  )

  # Replace NaN from all-NA rows with 0

  result$mean[is.nan(result$mean)]     <- 0
  result$sd[is.nan(result$sd)]         <- 0
  result$median[is.nan(result$median)] <- 0

  # Sort by descending mean importance
  result <- result[order(result$mean, decreasing = TRUE), ]
  rownames(result) <- NULL

  result
}


# ============================================================================
# Feature selection extraction
# ============================================================================

#' Extract selected (active) features from a trained model
#'
#' For models that perform explicit feature selection — LASSO (L1 zeroes out
#' coefficients) and OLS/LM (correlation + VIF filtering) — returns the
#' character vector of feature names that were actually retained.
#' For other model types (Ridge, PLS, RF, XGBoost, SVM), all features
#' participate in the model so NULL is returned.
#'
#' @param model_name      Character. One of the seven pipeline model names.
#' @param trained_result  List returned by \code{train_MODEL()}.
#' @param feature_names   Character vector of all feature names (optional;
#'   used only as a safety check).
#' @return Character vector of selected feature names, or NULL if the model
#'   does not perform explicit selection.
#' @export
extract_selected_features <- function(model_name, trained_result,
                                       feature_names = NULL) {

  mn <- tolower(model_name)

  if (mn == "lm") {
    # train_lm() returns $selected_features directly
    return(trained_result$selected_features)
  }

  if (mn == "lasso") {
    # LASSO: features with non-zero coefficients at best lambda
    model <- trained_result$model
    if (is.null(model)) return(NULL)
    coefs <- as.matrix(coef(model, s = model$lambda))
    coefs <- coefs[-1, , drop = TRUE]  # remove intercept
    nz <- names(coefs[abs(coefs) > 0])
    if (length(nz) == 0L) return(character(0))
    return(nz)
  }

  # Ridge, PLS, RF, XGBoost, SVM: no explicit feature selection
  NULL
}


#' Aggregate feature selection across repetitions
#'
#' For each feature, counts how many repetitions it was selected in and
#' computes the selection frequency.  Useful for assessing feature selection
#' stability across the Monte Carlo train/val/test splitting framework.
#'
#' @param sel_list          List of character vectors, one per repetition.
#'   Each vector contains the names of features selected in that rep.
#' @param all_feature_names Character vector of all possible feature names.
#' @return A \code{data.frame} with columns:
#'   \describe{
#'     \item{feature}{Feature name (character).}
#'     \item{n_selected}{Integer count of reps in which this feature was
#'       selected.}
#'     \item{freq_selected}{Proportion of reps (n_selected / n_reps).}
#'   }
#'   Rows are ordered by descending selection frequency.
#'   Returns NULL if \code{sel_list} is empty.
#' @export
aggregate_selection_across_reps <- function(sel_list, all_feature_names) {

  if (length(sel_list) == 0L) return(NULL)
  if (is.null(all_feature_names) || length(all_feature_names) == 0L) {
    return(NULL)
  }

  n_reps <- length(sel_list)

  # Count how many reps each feature appears in
  counts <- setNames(integer(length(all_feature_names)), all_feature_names)
  for (sel in sel_list) {
    if (is.null(sel)) next
    for (f in sel) {
      if (f %in% all_feature_names) {
        counts[f] <- counts[f] + 1L
      }
    }
  }

  result <- data.frame(
    feature       = all_feature_names,
    n_selected    = as.integer(counts),
    freq_selected = as.numeric(counts) / n_reps,
    stringsAsFactors = FALSE
  )

  # Sort by selection frequency (descending)
  result <- result[order(result$freq_selected, decreasing = TRUE), ]
  rownames(result) <- NULL
  result
}
