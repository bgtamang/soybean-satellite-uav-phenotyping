###############################################################################
# 00_setup.R -- shared setup for the analysis scripts
#
# Sourced at the top of every script in code/prediction/. Provides:
#   ROOT, IN_OUTPUTS, IN_DATA, IN_CODE, IN_LC   paths (inputs are read only)
#   res_dir(block), fig_dir(fig)    create and return results/prediction/<block>/ and figures/prediction/<fig>/
#   r2_fn, rmse_fn, cor2_fn, rho_fn, paired_ci, fmt   metrics and helpers
#   CELLS                           the 12 dataset x target combinations
#   BU_AC_TO_KG_HA, yield_to_kg_ha()   yield unit conversion
###############################################################################

`%||%` <- function(a, b) if (is.null(a)) b else a

## Repository root: the folder that holds code/, data/ and outputs/, found from the working directory or its
## parents, or set with the environment variable RS_ROOT.
.rs_root <- function() {
  is_root <- function(d) dir.exists(file.path(d, "code")) && dir.exists(file.path(d, "data")) && dir.exists(file.path(d, "outputs"))
  env <- Sys.getenv("RS_ROOT", unset = "")
  if (nzchar(env) && is_root(env)) return(normalizePath(env))
  d <- normalizePath(getwd())
  for (i in 1:6) {
    if (is_root(d)) return(d)
    d <- dirname(d)
  }
  stop("Cannot find the repository folder (with code/, data/ and outputs/). Run from it, or set RS_ROOT.")
}

ROOT       <- .rs_root()
IN_OUTPUTS <- file.path(ROOT, "outputs")                        # model outputs of the imagery pipeline (read only)
IN_DATA    <- file.path(ROOT, "data")                           # trial data, plot features, model input tables (read only)
IN_CODE    <- file.path(ROOT, "code", "imagery_pipeline")       # the pipeline that wrote IN_OUTPUTS (run on a cluster)
IN_LC      <- file.path(IN_OUTPUTS, "learning_curve")           # learning curves of ridge regression
stopifnot(dir.exists(IN_OUTPUTS), dir.exists(IN_DATA))

res_dir <- function(block) { d <- file.path(ROOT, "results", "prediction", block); dir.create(d, recursive = TRUE, showWarnings = FALSE); d }
fig_dir <- function(fig)   { d <- file.path(ROOT, "figures", "prediction", fig);   dir.create(d, recursive = TRUE, showWarnings = FALSE); d }

## ---- metrics ------------------------------------------------------------------
r2_fn   <- function(y, yhat) 1 - sum((y - yhat)^2) / sum((y - mean(y))^2)
rmse_fn <- function(y, yhat) sqrt(mean((y - yhat)^2))
cor2_fn <- function(y, yhat) cor(y, yhat)^2
rho_fn  <- function(y, yhat) cor(y, yhat, method = "spearman")
## Paired comparison over the repeated partitions. The 50 partitions share most of their plots (two training sets
## share ~85% of their plots), so the 50 differences are not independent and sd/sqrt(50) understates the uncertainty.
## CIs and p-values use the corrected resampled t statistic of Nadeau & Bengio (2003, Machine Learning 52: 239-281):
## variance of the mean = sd^2 * (1/J + n_test/n_train) instead of sd^2 / J. Within-site partitions hold out 15% of the
## plots for testing and the other 85% train the model (the validation plots tune it, so they count as training):
## n_test/n_train = 15/85, which widens intervals ~3.1-fold for J = 50.
## Not used for the pooling curve (09_site_transfer.R), where 25-90% of the receiving-site plots are test plots.
NB_RATIO <- 15 / 85
paired_ci <- function(d, level = 0.95, ratio = NB_RATIO) {
  d <- d[is.finite(d)]; n <- length(d); se <- sd(d) * sqrt(1 / n + ratio)
  tq <- qt(1 - (1 - level) / 2, n - 1)
  c(mean = mean(d), lo = mean(d) - tq * se, hi = mean(d) + tq * se,
    win = mean(d > 0), n = n, p_t = 2 * pt(-abs(mean(d) / se), n - 1))
}
fmt <- function(x, k = 3) formatC(x, format = "f", digits = k)

## ---- design constants -------------------------------------------------------------
LOCATIONS <- c("SF", "EF")
PLATFORMS <- c("UAV", "SATELLITE", "COMBINED")
TARGETS   <- c("peak_lai", "yield")
CELLS     <- expand.grid(location = LOCATIONS, platform = PLATFORMS, target = TARGETS,
                         stringsAsFactors = FALSE)
CELLS$dataset <- paste(CELLS$location, CELLS$platform, sep = "_")
BASE_LEARNERS <- c("lasso", "ridge", "rf", "svm")
STACK_NAME    <- "stacked_ridge"
TARGET_LABEL  <- c(peak_lai = "Peak LAI", yield = "Yield")
PLATFORM_LABEL <- c(UAV = "UAV", SATELLITE = "Satellite", COMBINED = "Combined")
LOCATION_LABEL <- c(SF = "SoyFACE", EF = "Energy Farm")

## ---- yield unit ---------------------------------------------------------------------------
## Yield in every input (trial file, harmonized tables, model outputs) is in bu ac-1 (60-lb bushel, 13% moisture).
## R2, cor2, ICC and other ratios are unit-free; quantities in target units (bias, RMSE, MAE, means, SDs) are converted
## to kg ha-1 when a script writes its CSV, variances by the square.
BU_AC_TO_KG_HA <- 67.25
UNIT_LABEL <- c(peak_lai = "m2 m-2", yield = "kg ha-1")
yield_to_kg_ha <- function(d, cols, power = 1, target = d$target) {
  y <- !is.na(target) & target == "yield"
  for (cl in cols) d[[cl]][y] <- d[[cl]][y] * BU_AC_TO_KG_HA^power
  d
}

cat("[00_setup] ROOT =", ROOT, "\n")
