###############################################################################
# utils_metrics.R
# ---------------
# Performance metrics for the Soybean Remote Sensing Pipeline.
#
# Purpose : Calculate regression performance metrics with statistically
#           correct definitions. The R-squared implementation uses the
#           coefficient of determination (1 - SS_res/SS_tot), NOT the
#           squared Pearson correlation.
#
# License : MIT (see license.txt)
#
# Dependencies: base R only (no external packages required)
#
# References:
#   Kvalseth, T.O. (1985). Cautionary note about R-squared.
#     The American Statistician, 39(4), 279-285.
#   Alexander, D.L.J., Tropsha, A., & Winkler, D.A. (2015).
#     Beware of R-squared: simple, unambiguous assessment of the
#     prediction accuracy of QSAR and QSPR models. Journal of Chemical
#     Information and Modeling, 55(7), 1316-1322.
#   Boulesteix, A.-L., Wilson, R., & Hapfelmeier, A. (2017). Towards
#     evidence-based computational statistics: lessons from clinical
#     research on the role and design of real-data benchmark studies.
#     BMC Medical Research Methodology, 17(1), 138.
#   Chicco, D., Warrens, M.J., & Jurman, G. (2021). The coefficient of
#     determination R-squared is more informative than SMAPE, MAE, MAPE,
#     MSE and RMSE in regression analysis evaluation. PeerJ Computer
#     Science, 7, e623.
###############################################################################


# =============================================================================
# INTERNAL VALIDATION HELPERS
# =============================================================================

#' Validate paired numeric vectors for metric computation
#'
#' Checks that observed and predicted are numeric vectors of equal length,
#' contain at least \code{min_obs} non-NA paired observations, and are not
#' entirely constant (where relevant).
#'
#' @param observed  Numeric vector of observed (ground-truth) values.
#' @param predicted Numeric vector of predicted (model) values.
#' @param min_obs   Minimum number of complete (non-NA) pairs required.
#' @param fn_name   Character string with the calling function name for
#'                  informative error messages.
#' @return A list with elements \code{$obs} and \code{$pred}, both numeric
#'         vectors with NA pairs removed.
#' @keywords internal
.validate_metric_inputs <- function(observed, predicted, min_obs = 2L,
                                    fn_name = "calc_metric") {


  # --- Type checks ---
  if (!is.numeric(observed)) {
    stop(fn_name, ": 'observed' must be numeric, got ", class(observed)[1],
         call. = FALSE)
  }
  if (!is.numeric(predicted)) {
    stop(fn_name, ": 'predicted' must be numeric, got ", class(predicted)[1],
         call. = FALSE)
  }

  # --- Coerce to plain vectors (drop names, dim, etc.) ---
  observed  <- as.vector(observed)
  predicted <- as.vector(predicted)

  # --- Length check ---
  if (length(observed) != length(predicted)) {
    stop(fn_name, ": 'observed' and 'predicted' must have the same length (",
         length(observed), " vs ", length(predicted), ")", call. = FALSE)
  }
  if (length(observed) == 0L) {
    stop(fn_name, ": input vectors are empty (length 0)", call. = FALSE)
  }


  # --- Remove NA pairs ---
  complete <- !is.na(observed) & !is.na(predicted)
  n_complete <- sum(complete)

  if (n_complete < min_obs) {
    stop(fn_name, ": need at least ", min_obs,
         " non-NA observation pairs, but only ", n_complete, " available",
         call. = FALSE)
  }

  # --- Check for non-finite values ---
  obs  <- observed[complete]
  pred <- predicted[complete]

  if (any(!is.finite(obs)) || any(!is.finite(pred))) {
    stop(fn_name, ": inputs contain Inf or NaN values after NA removal",
         call. = FALSE)
  }

  list(obs = obs, pred = pred)
}


# =============================================================================
# AGGREGATE METRIC CALCULATION
# =============================================================================

#' Calculate All Performance Metrics
#'
#' Computes the regression metrics (R2, R2_cor, RMSE, MAE, Bias, MAPE,
#' NRMSE) in one call.
#' Requires at least 5 non-NA paired observations to ensure meaningful
#' metric estimates. This threshold is conservative: with fewer than 5
#' observations, confidence in any metric is extremely low.
#'
#' @param observed  Numeric vector of observed values.
#' @param predicted Numeric vector of predicted values.
#' @return A named list with the following elements:
#'   \describe{
#'     \item{R2}{Coefficient of determination (1 - SS_res/SS_tot), can be negative}
#'     \item{R2_cor}{Correlation-based R² (cor^2), always 0-1, for comparison with correlation-based R2}
#'     \item{RMSE}{Root mean squared error}
#'     \item{MAE}{Mean absolute error}
#'     \item{Bias}{Mean bias (positive = overprediction)}
#'     \item{MAPE}{Mean absolute percentage error}
#'     \item{NRMSE}{Normalized RMSE (percent)}
#'     \item{n_obs}{Number of non-NA observation pairs used}
#'   }
#' @export
calc_all_metrics <- function(observed, predicted) {

  # Validate with the higher threshold of 5 observations
  v <- .validate_metric_inputs(observed, predicted, min_obs = 5L,
                               fn_name = "calc_all_metrics")

  # Use the cleaned vectors (NAs removed) for all computations
  obs  <- v$obs
  pred <- v$pred
  n    <- length(obs)

  # --- Compute all metrics ---
  obs_mean <- mean(obs)
  residuals <- obs - pred

  ss_tot <- sum((obs - obs_mean)^2)
  ss_res <- sum(residuals^2)

  # R2 (SS-based, can be negative)
  if (ss_tot < .Machine$double.eps) {
    r2 <- NA_real_
  } else {
    r2 <- 1.0 - (ss_res / ss_tot)
  }

  # R2_cor (correlation-based, always 0-1)
  # for comparison with cor()^2
  r2_cor <- cor(obs, pred)^2

  # RMSE
  rmse <- sqrt(mean(residuals^2))

  # MAE
  mae <- mean(abs(residuals))

  # Bias
  bias <- mean(pred - obs)

  # MAPE (with default epsilon = 1e-2)
  epsilon <- 1e-2
  mape <- mean(abs(residuals) / (abs(obs) + epsilon)) * 100.0

  # NRMSE
  if (abs(obs_mean) < .Machine$double.eps) {
    nrmse <- NA_real_
  } else {
    nrmse <- (rmse / abs(obs_mean)) * 100.0
  }

  list(
    R2     = r2,
    R2_cor = r2_cor,
    RMSE   = rmse,
    MAE    = mae,
    Bias   = bias,
    MAPE   = mape,
    NRMSE  = nrmse,
    n_obs  = n
  )
}


# =============================================================================
# AGGREGATION ACROSS REPEATED SUB-SAMPLES
# =============================================================================

#' Aggregate Metrics Across Repeated Sub-Sampling Repetitions
#'
#' Takes a list of per-repetition metric lists (each produced by
#' \code{calc_all_metrics}) and computes summary statistics with
#' confidence intervals.
#'
#' ============================================================================
#' METHODOLOGICAL NOTE ON CONFIDENCE INTERVALS
#' ============================================================================
#'
#' The confidence intervals computed here are PERCENTILE-BASED intervals
#' from the empirical distribution of metrics across repeated random
#' train/val/test splits (repeated sub-sampling or Monte Carlo
#' cross-validation). They are NOT bootstrap confidence intervals.
#'
#' The key distinction (Boulesteix et al., 2017):
#'
#'   - Repeated sub-sampling: Each repetition draws a NEW random split
#'     from the full data set, trains a model, and evaluates it. The
#'     variability reflects both data splitting randomness and model
#'     fitting randomness.
#'
#'   - Bootstrap: Resamples from a FIXED set of predictions to estimate
#'     the sampling distribution of a metric.
#'
#' These repeated sub-sampling CIs tend to be wider than bootstrap CIs
#' because they capture the additional variability due to the random
#' split. This is generally a more honest reflection of uncertainty in
#' the reported performance.
#'
#' Reference:
#'   Boulesteix, A.-L., Wilson, R., & Hapfelmeier, A. (2017).
#'     "Towards evidence-based computational statistics: lessons from
#'     clinical research on the role and design of real-data benchmark
#'     studies." BMC Medical Research Methodology, 17(1), 138.
#'
#' ============================================================================
#'
#' @param metrics_list A list of lists, where each inner list is the
#'        output of \code{calc_all_metrics} (one per repetition).
#' @param ci_level Confidence level for the percentile interval.
#'        Default: 0.95 (i.e., 95% CI).
#' @return A data.frame with one row per metric and columns:
#'   \describe{
#'     \item{metric}{Name of the metric}
#'     \item{mean}{Mean value across repetitions}
#'     \item{sd}{Standard deviation across repetitions}
#'     \item{ci_lower}{Lower bound of the percentile CI}
#'     \item{ci_upper}{Upper bound of the percentile CI}
#'     \item{n_reps}{Number of repetitions used}
#'   }
#' @export
aggregate_metrics_across_reps <- function(metrics_list, ci_level = 0.95) {

  # --- Input validation ---
  if (!is.list(metrics_list)) {
    stop("aggregate_metrics_across_reps: 'metrics_list' must be a list",
         call. = FALSE)
  }
  if (length(metrics_list) < 2L) {
    stop("aggregate_metrics_across_reps: need at least 2 repetitions, got ",
         length(metrics_list), call. = FALSE)
  }
  if (!is.numeric(ci_level) || length(ci_level) != 1L ||
      ci_level <= 0 || ci_level >= 1) {
    stop("aggregate_metrics_across_reps: 'ci_level' must be in (0, 1)",
         call. = FALSE)
  }

  # Validate that each element is a list with expected metric names
  # R2_cor is optional (results without it are accepted)
  expected_metrics <- c("R2", "R2_cor", "RMSE", "MAE", "Bias", "MAPE", "NRMSE")
  required_metrics <- c("R2", "RMSE", "MAE", "Bias", "MAPE", "NRMSE")

  for (i in seq_along(metrics_list)) {
    if (!is.list(metrics_list[[i]])) {
      stop("aggregate_metrics_across_reps: element ", i,
           " of metrics_list is not a list", call. = FALSE)
    }
    # Only require core metrics; R2_cor is optional
    missing_names <- setdiff(required_metrics, names(metrics_list[[i]]))
    if (length(missing_names) > 0L) {
      stop("aggregate_metrics_across_reps: element ", i,
           " is missing metrics: ", paste(missing_names, collapse = ", "),
           call. = FALSE)
    }
  }

  n_reps <- length(metrics_list)
  alpha  <- 1.0 - ci_level

  # --- Extract each metric into a numeric vector across reps ---
  results <- data.frame(
    metric   = character(0),
    mean     = numeric(0),
    sd       = numeric(0),
    ci_lower = numeric(0),
    ci_upper = numeric(0),
    n_reps   = integer(0),
    stringsAsFactors = FALSE
  )

  for (m_name in expected_metrics) {
    # Extract values, handling potential NAs
    vals <- vapply(metrics_list, function(x) {
      v <- x[[m_name]]
      if (is.null(v) || length(v) == 0L) return(NA_real_)
      as.numeric(v)
    }, numeric(1))

    # Count non-NA values
    valid_vals <- vals[!is.na(vals)]
    n_valid    <- length(valid_vals)

    if (n_valid >= 2L) {
      m_mean <- mean(valid_vals)
      m_sd   <- sd(valid_vals)
      # Percentile-based CI (NOT bootstrap -- see methodological note above)
      ci_lo  <- as.numeric(quantile(valid_vals, probs = alpha / 2))
      ci_hi  <- as.numeric(quantile(valid_vals, probs = 1 - alpha / 2))
    } else {
      m_mean <- if (n_valid == 1L) valid_vals[1] else NA_real_
      m_sd   <- NA_real_
      ci_lo  <- NA_real_
      ci_hi  <- NA_real_
    }

    results <- rbind(results, data.frame(
      metric   = m_name,
      mean     = m_mean,
      sd       = m_sd,
      ci_lower = ci_lo,
      ci_upper = ci_hi,
      n_reps   = n_valid,
      stringsAsFactors = FALSE
    ))
  }

  return(results)
}


###############################################################################
# END OF utils_metrics.R
###############################################################################
