###############################################################################
# utils_preprocessing.R
# ---------------------
# Preprocessing utilities for the Soybean Remote Sensing Pipeline.
#
# Purpose : All preprocessing that happens INSIDE the train/test split loop
#           to prevent data leakage. Every transformation learns its
#           parameters from the training set ONLY and then applies those
#           same parameters to validation and test sets.
#
# License : MIT (see license.txt)
#
# Dependencies: base R only (no external packages required)
#
# Design principle -- NO DATA LEAKAGE:
#   Every function in this file follows the strict rule that statistics
#   (means, medians, standard deviations, variance ratios, etc.) are
#   computed from the TRAINING set only and then applied identically to
#   validation and test sets. This prevents optimistic bias in reported
#   performance metrics.
#
# References:
#   Kaufman, S., Rosset, S., Perlich, C., & Stitelman, O. (2012).
#     "Leakage in data mining: Formulation, detection, and avoidance."
#     ACM TKDD, 6(4), 1-21.
#   Ambroise, C. & McLachlan, G.J. (2002). "Selection bias in gene
#     extraction on the basis of microarray gene-expression data."
#     PNAS, 99(10), 6562-6566.
#   Hastie, T., Tibshirani, R., & Friedman, J. (2009). The Elements
#     of Statistical Learning (2nd ed.). Springer.
#   Kuhn, M. & Johnson, K. (2013). Applied Predictive Modeling.
#     Springer. (Chapter 3: Data Pre-processing.)
###############################################################################


# =============================================================================
# INTERNAL HELPERS
# =============================================================================

#' Convert input to a numeric matrix
#'
#' Accepts a matrix, data.frame, or numeric vector and returns a numeric
#' matrix. This ensures uniform internal representation.
#'
#' @param X     A matrix, data.frame, or numeric vector.
#' @param label A character string identifying the argument (for errors).
#' @return A numeric matrix.
#' @keywords internal
.to_matrix <- function(X, label = "X") {
  if (is.null(X)) return(NULL)

  if (is.vector(X) && is.numeric(X)) {
    # Single observation or single feature -- treat as one-column matrix
    X <- matrix(X, ncol = 1)
  } else if (is.data.frame(X)) {
    # Convert data.frame to matrix; non-numeric columns will cause an error
    num_cols <- vapply(X, is.numeric, logical(1))
    if (!all(num_cols)) {
      stop("utils_preprocessing: '", label, "' contains non-numeric columns: ",
           paste(names(X)[!num_cols], collapse = ", "),
           ". All feature columns must be numeric.", call. = FALSE)
    }
    X <- as.matrix(X)
  } else if (!is.matrix(X)) {
    stop("utils_preprocessing: '", label,
         "' must be a matrix, data.frame, or numeric vector, got ",
         class(X)[1], call. = FALSE)
  }

  if (!is.numeric(X)) {
    stop("utils_preprocessing: '", label, "' must be numeric", call. = FALSE)
  }

  return(X)
}


#' Validate that column names are consistent across datasets
#'
#' @param X_train Training matrix (must have colnames).
#' @param X_other Another matrix to check against X_train.
#' @param label   Label for error messages.
#' @keywords internal
.check_colnames_match <- function(X_train, X_other, label = "X_val") {
  if (is.null(X_other)) return(invisible(NULL))
  if (ncol(X_train) != ncol(X_other)) {
    stop("utils_preprocessing: '", label, "' has ", ncol(X_other),
         " columns but X_train has ", ncol(X_train), call. = FALSE)
  }
  if (!is.null(colnames(X_train)) && !is.null(colnames(X_other))) {
    if (!identical(colnames(X_train), colnames(X_other))) {
      mismatched <- which(colnames(X_train) != colnames(X_other))
      stop("utils_preprocessing: column names in '", label,
           "' do not match X_train at positions: ",
           paste(utils::head(mismatched, 5), collapse = ", "),
           if (length(mismatched) > 5) " ..." else "",
           call. = FALSE)
    }
  }
  invisible(NULL)
}


# =============================================================================
# IMPUTATION (TRAINING-SET STATISTICS ONLY)
# =============================================================================

#' Impute Missing Values Using Training-Set Statistics Only
#'
#' Computes imputation values (column medians or means) from the training
#' data and applies them to training, validation, and test sets.
#'
#' ============================================================================
#' DATA LEAKAGE PREVENTION NOTE
#' ============================================================================
#' Imputation MUST use training statistics only to prevent data leakage
#' (Kaufman et al. 2012; Ambroise & McLachlan 2002).
#'
#' If imputation statistics are computed on the full dataset (including
#' validation/test), information from the test set "leaks" into the
#' training pipeline, leading to optimistically biased performance
#' estimates; the bias is subtle and hard to detect afterwards.
#' ============================================================================
#'
#' @param X_train A matrix or data.frame of training features (n_train x p).
#' @param X_val   Optional validation features (n_val x p). Default: NULL.
#' @param X_test  Optional test features (n_test x p). Default: NULL.
#' @param method  Imputation method: "median" (default, robust to outliers)
#'                or "mean".
#' @return A list with elements:
#'   \describe{
#'     \item{X_train}{Imputed training matrix}
#'     \item{X_val}{Imputed validation matrix (NULL if input was NULL)}
#'     \item{X_test}{Imputed test matrix (NULL if input was NULL)}
#'     \item{impute_params}{Named list with \code{$method}, \code{$values}
#'       (named numeric vector of per-column imputation values computed
#'       from training data)}
#'   }
#' @export
impute_missing_trainonly <- function(X_train, X_val = NULL, X_test = NULL,
                                    method = "median") {

  # --- Input validation ---
  X_train <- .to_matrix(X_train, "X_train")
  X_val   <- .to_matrix(X_val,   "X_val")
  X_test  <- .to_matrix(X_test,  "X_test")

  if (!is.null(X_val))  .check_colnames_match(X_train, X_val,  "X_val")
  if (!is.null(X_test)) .check_colnames_match(X_train, X_test, "X_test")

  method <- match.arg(method, c("median", "mean"))

  p <- ncol(X_train)

  # --- Compute imputation values from training data only ---
  impute_fn <- if (method == "median") median else mean

  impute_values <- vapply(seq_len(p), function(j) {
    col_vals <- X_train[, j]
    non_na   <- col_vals[!is.na(col_vals)]

    if (length(non_na) == 0L) {
      # Column is entirely NA in training data.
      # Set imputation value to 0 (a neutral value for centered/scaled data).
      # This is a deliberate choice: if a feature has no training signal,
      # it should contribute nothing (zero after centering).
      return(0.0)
    }

    impute_fn(non_na)
  }, numeric(1))

  # Preserve column names if available
  if (!is.null(colnames(X_train))) {
    names(impute_values) <- colnames(X_train)
  }

  # --- Apply imputation ---
  .apply_impute <- function(X, values) {
    if (is.null(X)) return(NULL)
    for (j in seq_len(ncol(X))) {
      na_mask <- is.na(X[, j])
      if (any(na_mask)) {
        X[na_mask, j] <- values[j]
      }
    }
    X
  }

  X_train <- .apply_impute(X_train, impute_values)
  X_val   <- .apply_impute(X_val,   impute_values)
  X_test  <- .apply_impute(X_test,  impute_values)

  list(
    X_train       = X_train,
    X_val         = X_val,
    X_test        = X_test,
    impute_params = list(method = method, values = impute_values)
  )
}


# =============================================================================
# FEATURE SCALING (TRAINING-SET STATISTICS ONLY)
# =============================================================================

#' Scale Features Using Training-Set Statistics Only
#'
#' Computes centering and scaling parameters from the training data and
#' applies them to all provided datasets.
#'
#' ============================================================================
#' DATA LEAKAGE PREVENTION NOTE
#' ============================================================================
#' Scaling MUST use training statistics only. SVM-RBF and PLS are
#' sensitive to feature scale (Hastie et al. 2009, Ch. 12 & 18).
#'
#' If scaling parameters (mean, sd) are computed on the full dataset,
#' the training set effectively "sees" the distribution of the test set,
#' leading to information leakage. This biases kernel widths in SVM-RBF,
#' distorts loading weights in PLS, and inflates performance estimates.
#' ============================================================================
#'
#' @param X_train A matrix or data.frame of training features (n_train x p).
#' @param X_val   Optional validation features. Default: NULL.
#' @param X_test  Optional test features. Default: NULL.
#' @param method  Scaling method: "z-score" (default) subtracts mean and
#'                divides by sd; "min-max" scales to [0, 1] using training
#'                min and max; "center" subtracts mean only.
#' @return A list with elements:
#'   \describe{
#'     \item{X_train}{Scaled training matrix}
#'     \item{X_val}{Scaled validation matrix (NULL if input was NULL)}
#'     \item{X_test}{Scaled test matrix (NULL if input was NULL)}
#'     \item{scale_params}{Named list with \code{$method}, \code{$center}
#'       (per-column centers), \code{$scale} (per-column scale factors).
#'       For z-score: center=mean, scale=sd.
#'       For min-max: center=min, scale=(max-min).
#'       For center-only: center=mean, scale=1.}
#'   }
#' @export
scale_features_trainonly <- function(X_train, X_val = NULL, X_test = NULL,
                                    method = "z-score") {

  # --- Input validation ---
  X_train <- .to_matrix(X_train, "X_train")
  X_val   <- .to_matrix(X_val,   "X_val")
  X_test  <- .to_matrix(X_test,  "X_test")

  if (!is.null(X_val))  .check_colnames_match(X_train, X_val,  "X_val")
  if (!is.null(X_test)) .check_colnames_match(X_train, X_test, "X_test")

  method <- match.arg(method, c("z-score", "min-max", "center"))

  p <- ncol(X_train)

  # --- Compute scaling parameters from training data only ---
  center_vals <- numeric(p)
  scale_vals  <- numeric(p)

  for (j in seq_len(p)) {
    col <- X_train[, j]
    non_na <- col[!is.na(col)]

    if (length(non_na) == 0L) {
      # Entirely NA column: center = 0, scale = 1 (identity transform)
      center_vals[j] <- 0.0
      scale_vals[j]  <- 1.0
      next
    }

    if (method == "z-score") {
      center_vals[j] <- mean(non_na)
      s <- sd(non_na)
      # Handle zero-variance features: if sd = 0, set scale to 1
      # so the feature becomes centered at 0 but not divided by 0.
      # This is equivalent to caret::preProcess behavior.
      scale_vals[j] <- if (is.na(s) || s < .Machine$double.eps) 1.0 else s

    } else if (method == "min-max") {
      col_min <- min(non_na)
      col_max <- max(non_na)
      center_vals[j] <- col_min
      range_val <- col_max - col_min
      # Handle zero-range features
      scale_vals[j] <- if (range_val < .Machine$double.eps) 1.0 else range_val

    } else if (method == "center") {
      center_vals[j] <- mean(non_na)
      scale_vals[j]  <- 1.0
    }
  }

  # Preserve column names
  if (!is.null(colnames(X_train))) {
    names(center_vals) <- colnames(X_train)
    names(scale_vals)  <- colnames(X_train)
  }

  # --- Apply scaling: X_scaled = (X - center) / scale ---
  .apply_scale <- function(X, centers, scales) {
    if (is.null(X)) return(NULL)
    # Vectorized column-wise operation using sweep()
    X <- sweep(X, 2, centers, FUN = "-")
    X <- sweep(X, 2, scales,  FUN = "/")
    X
  }

  X_train <- .apply_scale(X_train, center_vals, scale_vals)
  X_val   <- .apply_scale(X_val,   center_vals, scale_vals)
  X_test  <- .apply_scale(X_test,  center_vals, scale_vals)

  list(
    X_train      = X_train,
    X_val        = X_val,
    X_test       = X_test,
    scale_params = list(
      method = method,
      center = center_vals,
      scale  = scale_vals
    )
  )
}


# =============================================================================
# NEAR-ZERO VARIANCE REMOVAL (TRAINING-SET BASED)
# =============================================================================

#' Remove Near-Zero Variance Features Using Training-Set Statistics Only
#'
#' Identifies features with near-zero variance in the training data and
#' removes them from all provided datasets. This prevents degenerate
#' features from destabilizing models (especially PLS and regularized
#' regression).
#'
#' ============================================================================
#' DATA LEAKAGE PREVENTION NOTE
#' ============================================================================
#' NZV detection on training data only prevents information leakage
#' about test set variance.
#'
#' If NZV filtering uses the full dataset, the decision of which features
#' to keep is influenced by the test data distribution. This is a form of
#' feature selection leakage (Ambroise & McLachlan, 2002).
#' ============================================================================
#'
#' The NZV criteria follow the caret package convention (Kuhn, 2008):
#'   1. Frequency ratio: ratio of the frequency of the most common value
#'      to the frequency of the second most common value exceeds
#'      \code{freq_cut}.
#'   2. Unique value percentage: number of unique values / n * 100 is
#'      below \code{unique_cut}.
#'
#' A feature is flagged as NZV if BOTH conditions are met.
#'
#' @param X_train   Training matrix or data.frame (n_train x p).
#' @param X_val     Optional validation features. Default: NULL.
#' @param X_test    Optional test features. Default: NULL.
#' @param freq_cut  Frequency ratio cutoff. Default: 95/5 = 19.
#' @param unique_cut Percentage of unique values cutoff. Default: 10.
#' @return A list with elements:
#'   \describe{
#'     \item{X_train}{Training matrix with NZV columns removed}
#'     \item{X_val}{Validation matrix with NZV columns removed (NULL if NULL)}
#'     \item{X_test}{Test matrix with NZV columns removed (NULL if NULL)}
#'     \item{nzv_cols_removed}{Character vector of removed column names
#'       (or integer indices if no column names)}
#'   }
#' @export
remove_nzv_trainonly <- function(X_train, X_val = NULL, X_test = NULL,
                                 freq_cut = 95/5, unique_cut = 10) {

  # --- Input validation ---
  X_train <- .to_matrix(X_train, "X_train")
  X_val   <- .to_matrix(X_val,   "X_val")
  X_test  <- .to_matrix(X_test,  "X_test")

  if (!is.null(X_val))  .check_colnames_match(X_train, X_val,  "X_val")
  if (!is.null(X_test)) .check_colnames_match(X_train, X_test, "X_test")

  if (!is.numeric(freq_cut) || length(freq_cut) != 1L || freq_cut <= 0) {
    stop("remove_nzv_trainonly: 'freq_cut' must be a positive number",
         call. = FALSE)
  }
  if (!is.numeric(unique_cut) || length(unique_cut) != 1L ||
      unique_cut <= 0 || unique_cut > 100) {
    stop("remove_nzv_trainonly: 'unique_cut' must be in (0, 100]",
         call. = FALSE)
  }

  p       <- ncol(X_train)
  n_train <- nrow(X_train)
  nzv_flags <- logical(p)

  for (j in seq_len(p)) {
    col <- X_train[, j]
    non_na <- col[!is.na(col)]

    if (length(non_na) == 0L) {
      # Entirely NA column is definitely NZV
      nzv_flags[j] <- TRUE
      next
    }

    # --- Criterion 1: Frequency ratio ---
    tab <- sort(table(non_na), decreasing = TRUE)
    if (length(tab) <= 1L) {
      # Only one unique value (or all the same) => zero variance
      freq_ratio <- Inf
    } else {
      freq_ratio <- as.numeric(tab[1]) / max(as.numeric(tab[2]), 1)
    }

    # --- Criterion 2: Unique value percentage ---
    n_unique    <- length(tab)
    pct_unique  <- (n_unique / n_train) * 100.0

    # NZV if BOTH conditions are met
    nzv_flags[j] <- (freq_ratio >= freq_cut) && (pct_unique <= unique_cut)
  }

  # --- Identify columns to remove ---
  nzv_indices <- which(nzv_flags)

  if (!is.null(colnames(X_train))) {
    nzv_cols_removed <- colnames(X_train)[nzv_indices]
  } else {
    nzv_cols_removed <- nzv_indices
  }

  # --- Remove NZV columns ---
  if (length(nzv_indices) > 0L) {
    keep_cols <- setdiff(seq_len(p), nzv_indices)

    if (length(keep_cols) == 0L) {
      warning("remove_nzv_trainonly: ALL columns flagged as NZV. ",
              "Returning empty matrices. Consider relaxing freq_cut/unique_cut.",
              call. = FALSE)
      X_train <- X_train[, integer(0), drop = FALSE]
      if (!is.null(X_val))  X_val  <- X_val[,  integer(0), drop = FALSE]
      if (!is.null(X_test)) X_test <- X_test[, integer(0), drop = FALSE]
    } else {
      X_train <- X_train[, keep_cols, drop = FALSE]
      if (!is.null(X_val))  X_val  <- X_val[,  keep_cols, drop = FALSE]
      if (!is.null(X_test)) X_test <- X_test[, keep_cols, drop = FALSE]
    }

    message("remove_nzv_trainonly: removed ", length(nzv_indices),
            " near-zero variance column(s): ",
            paste(utils::head(nzv_cols_removed, 10), collapse = ", "),
            if (length(nzv_cols_removed) > 10) " ..." else "")
  } else {
    message("remove_nzv_trainonly: no near-zero variance columns detected")
  }

  list(
    X_train          = X_train,
    X_val            = X_val,
    X_test           = X_test,
    nzv_cols_removed = nzv_cols_removed
  )
}


# =============================================================================
# FULL PREPROCESSING PIPELINE
# =============================================================================

#' Complete Preprocessing Pipeline (Inside Split Loop)
#'
#' Chains imputation, NZV removal, and optional scaling in the correct
#' order, all using training-set statistics only. This function is the
#' primary entry point for preprocessing within each train/val/test split.
#'
#' Pipeline order:
#'   1. Impute missing values (training statistics)
#'   2. Remove near-zero variance features (training statistics)
#'   3. Scale features if requested (training statistics)
#'
#' This ordering is intentional:
#'   - Imputation before NZV ensures variance is computed on complete data.
#'   - NZV before scaling removes degenerate features that could have
#'     sd = 0 (avoiding division-by-zero in z-score scaling).
#'   - Scaling last ensures the final feature space is normalized.
#'
#' @param X_train      Training features (n_train x p).
#' @param X_val        Validation features (n_val x p). Can be NULL.
#' @param X_test       Test features (n_test x p). Can be NULL.
#' @param config       Configuration list. Expected sub-elements:
#'   \describe{
#'     \item{config$preprocessing$impute_method}{Character: "median" or "mean"}
#'     \item{config$preprocessing$nzv_freq_cut}{Numeric: NZV frequency cutoff}
#'     \item{config$preprocessing$nzv_unique_cut}{Numeric: NZV unique pct cutoff}
#'     \item{config$preprocessing$scale_method}{Character: "z-score", "min-max",
#'       or "center"}
#'   }
#'   If config or sub-elements are NULL, defaults are used.
#' @param needs_scaling Logical. If TRUE, apply feature scaling as step 3.
#'                      Default: FALSE (e.g., Random Forest does not need it).
#' @return A list with elements:
#'   \describe{
#'     \item{X_train}{Fully preprocessed training matrix}
#'     \item{X_val}{Fully preprocessed validation matrix (or NULL)}
#'     \item{X_test}{Fully preprocessed test matrix (or NULL)}
#'     \item{preprocess_params}{Named list containing:
#'       \code{$impute_params}, \code{$nzv_cols_removed},
#'       \code{$scale_params} (NULL if scaling was not applied)}
#'   }
#' @export
preprocess_pipeline <- function(X_train, X_val, X_test, config,
                                needs_scaling = FALSE) {

  # --- Extract configuration with safe defaults ---
  impute_method  <- tryCatch(config$preprocessing$impute_method,
                             error = function(e) "median")
  if (is.null(impute_method)) impute_method <- "median"

  nzv_freq_cut   <- tryCatch(config$preprocessing$nzv_freq_cut,
                              error = function(e) 95/5)
  if (is.null(nzv_freq_cut)) nzv_freq_cut <- 95/5

  nzv_unique_cut <- tryCatch(config$preprocessing$nzv_unique_cut,
                              error = function(e) 10)
  if (is.null(nzv_unique_cut)) nzv_unique_cut <- 10

  scale_method   <- tryCatch(config$preprocessing$scale_method,
                              error = function(e) "z-score")
  if (is.null(scale_method)) scale_method <- "z-score"

  # --- Step 1: Impute missing values ---
  impute_result <- impute_missing_trainonly(
    X_train = X_train,
    X_val   = X_val,
    X_test  = X_test,
    method  = impute_method
  )
  X_train <- impute_result$X_train
  X_val   <- impute_result$X_val
  X_test  <- impute_result$X_test

  # --- Step 2: Remove near-zero variance features ---
  nzv_result <- remove_nzv_trainonly(
    X_train    = X_train,
    X_val      = X_val,
    X_test     = X_test,
    freq_cut   = nzv_freq_cut,
    unique_cut = nzv_unique_cut
  )
  X_train <- nzv_result$X_train
  X_val   <- nzv_result$X_val
  X_test  <- nzv_result$X_test

  # Check that we still have features remaining
  if (ncol(X_train) == 0L) {
    warning("preprocess_pipeline: no features remain after NZV removal. ",
            "Model fitting will likely fail.", call. = FALSE)
  }

  # --- Step 3: Scale features (optional) ---
  scale_params <- NULL
  if (needs_scaling && ncol(X_train) > 0L) {
    scale_result <- scale_features_trainonly(
      X_train = X_train,
      X_val   = X_val,
      X_test  = X_test,
      method  = scale_method
    )
    X_train      <- scale_result$X_train
    X_val        <- scale_result$X_val
    X_test       <- scale_result$X_test
    scale_params <- scale_result$scale_params
  }

  list(
    X_train           = X_train,
    X_val             = X_val,
    X_test            = X_test,
    preprocess_params = list(
      impute_params    = impute_result$impute_params,
      nzv_cols_removed = nzv_result$nzv_cols_removed,
      scale_params     = scale_params
    )
  )
}


###############################################################################
# END OF utils_preprocessing.R
###############################################################################
