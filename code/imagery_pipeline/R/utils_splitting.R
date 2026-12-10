###############################################################################
# utils_splitting.R
# -----------------
# Plot-aware stratified splitting for the Soybean Remote Sensing Pipeline.
#
# Purpose : Create train/validation/test splits at the PLOT level to
#           prevent data leakage from spatial autocorrelation. Multiple
#           observations from the same plot must never appear in different
#           splits. Stratification ensures representation of experimental
#           design factors (Spacing, Leaf_type) and target variable
#           distribution in each split.
#
# License : MIT (see license.txt)
#
# Dependencies: base R (with dplyr and tidyr available but not strictly
#               required -- this file uses base R for all core logic to
#               minimize external dependencies)
#
# References:
#   Roberts, D.R., Bahn, V., Ciuti, S., Boyce, M.S., Elith, J.,
#     Guillera-Arroita, G., ... & Dormann, C.F. (2017). "Cross-validation
#     strategies for data with temporal, spatial, hierarchical, or
#     phylogenetic structure." Ecography, 40(8), 913-929.
#     -- Foundational reference for spatial CV and plot-level splitting.
#
#   Wolpert, D.H. (1992). "Stacked generalization." Neural Networks,
#     5(2), 241-259.
#     -- Introduces stacking; OOF predictions prevent leakage
#        in the stacking meta-learner.
#
#   Brenning, A. (2012). "Spatial cross-validation and bootstrap for the
#     assessment of prediction rules in remote sensing: The R package
#     sperrorest." IGARSS 2012, 5372-5375.
#     -- Practical implementation of spatial CV for remote sensing.
###############################################################################


# =============================================================================
# INTERNAL HELPERS
# =============================================================================

#' Build a genotype-level summary table for splitting
#'
#' Aggregates the observation-level data to one row per GENOTYPE (BC3_ID),
#' not per plot.  This prevents data leakage when the same genotype appears
#' in multiple plots (e.g., two spacings, or replicated checks).  By splitting
#' at the genotype level, all plots of a given BC3_ID go to the same split,
#' and the model must generalize to unseen genotypes.
#'
#' Falls back to plot-level if no 'BC3_ID' column exists.
#'
#' @param data       A data.frame with columns Plot_ID, BC3_ID (optional),
#'                   Spacing, Leaf_type, and the target variable.
#' @param target_var Character name of the target variable column.
#' @return A data.frame with one row per genotype (or per plot if BC3_ID is
#'         absent): Line, Leaf_type, target_median, n_plots, plot_ids
#'         (comma-separated).
#' @keywords internal
.build_plot_summary <- function(data, target_var) {

  # Determine splitting unit: BC3_ID (genotype) preferred, Plot_ID (fallback).
  # BC3_ID groups all plots of the same genotype (across spacings) together,
  # preventing genetic data leakage between splits.
  # Need >= 3 unique BC3_IDs for a 3-way train/val/test split.
  n_unique_ids <- if ("BC3_ID" %in% colnames(data) && !all(is.na(data$BC3_ID)))
                    length(unique(data$BC3_ID[!is.na(data$BC3_ID)])) else 0L
  has_id <- n_unique_ids >= 3L

  if (has_id) {
    # ---- GENOTYPE-LEVEL SPLITTING ----
    # All plots of the same genotype (BC3_ID) go to the same split.
    # This prevents leakage when the same genotype appears in multiple
    # plots (different spacings within a location).
    ids <- unique(data$BC3_ID[!is.na(data$BC3_ID)])
    n_ids <- length(ids)

    result <- data.frame(
      Line          = as.character(ids),   # splitting unit (genotype ID)
      Plot_ID       = character(n_ids),    # comma-separated plot IDs
      Leaf_type     = character(n_ids),
      target_median = numeric(n_ids),
      n_plots       = integer(n_ids),
      n_obs         = integer(n_ids),
      stringsAsFactors = FALSE
    )

    for (i in seq_len(n_ids)) {
      idx <- which(data$BC3_ID == ids[i])
      plot_ids <- unique(as.character(data$Plot_ID[idx]))
      result$Plot_ID[i]       <- paste(plot_ids, collapse = ",")
      result$Leaf_type[i]     <- as.character(data$Leaf_type[idx[1]])
      result$target_median[i] <- median(data[[target_var]][idx], na.rm = TRUE)
      result$n_plots[i]       <- length(plot_ids)
      result$n_obs[i]         <- length(idx)
    }

    # Spacing is NOT used for stratification at genotype level because
    # a single genotype can have plots at both spacings.
    # Stratification uses Leaf_type x target_bin only.
    message("utils_splitting: GENOTYPE-LEVEL splitting on ", n_ids,
            " unique genotype IDs (", sum(result$n_plots), " total plots)")

  } else {
    # ---- PLOT-LEVEL FALLBACK ----
    # If no BC3_ID column or too few IDs, fall back to plot-level splitting.
    plots <- unique(as.character(data$Plot_ID))
    n_plots <- length(plots)

    result <- data.frame(
      Line          = plots,  # Use Plot_ID as the splitting unit
      Plot_ID       = plots,
      Leaf_type     = character(n_plots),
      target_median = numeric(n_plots),
      n_plots       = rep(1L, n_plots),
      n_obs         = integer(n_plots),
      stringsAsFactors = FALSE
    )

    for (i in seq_len(n_plots)) {
      idx <- which(as.character(data$Plot_ID) == plots[i])
      result$Leaf_type[i]     <- as.character(data$Leaf_type[idx[1]])
      result$target_median[i] <- median(data[[target_var]][idx], na.rm = TRUE)
      result$n_obs[i]         <- length(idx)
    }

    # Add Spacing for plot-level stratification
    if ("Spacing" %in% colnames(data)) {
      result$Spacing <- character(n_plots)
      for (i in seq_len(n_plots)) {
        idx <- which(as.character(data$Plot_ID) == plots[i])
        result$Spacing[i] <- as.character(data$Spacing[idx[1]])
      }
    }

    if (n_unique_ids > 0L) {
      message("utils_splitting: PLOT-LEVEL splitting (only ", n_unique_ids,
              " unique genotype IDs; need >= 3). ",
              n_plots, " unique plots.")
    } else {
      message("utils_splitting: PLOT-LEVEL splitting (no BC3_ID column found). ",
              n_plots, " unique plots.")
    }
  }

  return(result)
}


#' Create adaptive target bins for stratification
#'
#' Bins the target variable into quantile-based groups. Starts with
#' \code{n_bins} bins and reduces until every stratum (Spacing x Leaf_type
#' x target_bin) has at least \code{min_per_stratum} plots.
#'
#' @param plot_summary Data.frame from \code{.build_plot_summary}.
#' @param n_bins       Initial number of target bins.
#' @param min_per_stratum Minimum plots per stratum.
#' @return The plot_summary data.frame with an added \code{stratum} column.
#' @keywords internal
.create_strata <- function(plot_summary, n_bins, min_per_stratum) {

  if (n_bins < 1L) n_bins <- 1L

  for (nb in seq(n_bins, 1L, by = -1L)) {

    if (nb == 1L) {
      target_bin <- rep("bin_1", nrow(plot_summary))
    } else {
      # Quantile-based binning
      breaks <- quantile(plot_summary$target_median,
                         probs = seq(0, 1, length.out = nb + 1L),
                         na.rm = TRUE)
      # Make breaks unique to handle ties
      breaks <- unique(breaks)
      if (length(breaks) < 2L) {
        target_bin <- rep("bin_1", nrow(plot_summary))
      } else {
        target_bin <- cut(plot_summary$target_median,
                          breaks = breaks,
                          include.lowest = TRUE,
                          labels = paste0("bin_", seq_len(length(breaks) - 1L)))
        target_bin <- as.character(target_bin)
        # Handle NAs from cut (shouldn't happen with include.lowest, but be safe)
        target_bin[is.na(target_bin)] <- "bin_1"
      }
    }

    # Build stratum labels
    # Line-level splitting: use Leaf_type only (Spacing varies within Line)
    # Plot-level fallback: use Spacing x Leaf_type if Spacing column exists
    if ("Spacing" %in% colnames(plot_summary) &&
        !all(is.na(plot_summary$Spacing))) {
      stratum <- paste(plot_summary$Spacing,
                       plot_summary$Leaf_type,
                       target_bin,
                       sep = "__")
    } else {
      stratum <- paste(plot_summary$Leaf_type,
                       target_bin,
                       sep = "__")
    }

    # Check minimum counts per stratum
    tab <- table(stratum)
    min_count <- min(tab)

    if (min_count >= min_per_stratum || nb == 1L) {
      if (nb < n_bins) {
        message("utils_splitting: reduced target bins from ", n_bins,
                " to ", nb, " to ensure min ", min_per_stratum,
                " plots per stratum (actual min: ", min_count, ")")
      }
      plot_summary$target_bin <- target_bin
      plot_summary$stratum    <- stratum
      return(plot_summary)
    }
  }

  # Should not reach here, but just in case
  plot_summary$target_bin <- "bin_1"
  plot_summary$stratum    <- paste(plot_summary$Spacing,
                                   plot_summary$Leaf_type,
                                   "bin_1", sep = "__")
  return(plot_summary)
}


#' Stratified random assignment of plots to splits
#'
#' Within each stratum, randomly assigns plots to train/val/test with
#' approximately the specified proportions.
#'
#' @param plot_summary Data.frame with a \code{stratum} column.
#' @param train_prop   Proportion for training (e.g., 0.70).
#' @param val_prop     Proportion for validation (e.g., 0.15).
#' @return A character vector of split assignments ("train", "val", "test"),
#'         one per row of plot_summary.
#' @keywords internal
.stratified_assign <- function(plot_summary, train_prop, val_prop) {

  n <- nrow(plot_summary)
  assignment <- character(n)
  two_way <- (train_prop + val_prop) >= (1.0 - 1e-9)  # no test split requested

  strata <- unique(plot_summary$stratum)

  for (s in strata) {
    idx <- which(plot_summary$stratum == s)
    ns  <- length(idx)

    if (two_way) {
      # 2-way split: train + val only, no test
      n_train <- max(1L, round(ns * train_prop / (train_prop + val_prop)))
      n_val   <- ns - n_train
      n_test  <- 0L
      if (n_val < 0L) { n_train <- ns; n_val <- 0L }
    } else {
      # 3-way split: train + val + test
      n_train <- max(1L, round(ns * train_prop))
      n_val   <- max(1L, round(ns * val_prop))
      n_test  <- ns - n_train - n_val

      # If stratum is very small, ensure we have at least something in each
      if (n_test < 0L) {
        # Not enough plots for 3-way split in this stratum.
        # Prioritize: train > val > test
        if (ns == 1L) {
          n_train <- 1L; n_val <- 0L; n_test <- 0L
        } else if (ns == 2L) {
          n_train <- 1L; n_val <- 1L; n_test <- 0L
        } else {
          n_train <- ns - 2L; n_val <- 1L; n_test <- 1L
        }
      }
    }

    # Randomly permute indices within stratum
    shuffled <- sample(idx)

    if (n_train > 0L)
      assignment[shuffled[1:n_train]] <- "train"
    if (n_val > 0L)
      assignment[shuffled[(n_train + 1):(n_train + n_val)]] <- "val"
    if (n_test > 0L)
      assignment[shuffled[(n_train + n_val + 1):ns]] <- "test"
  }

  # Any unassigned (edge case) go to train
  assignment[assignment == ""] <- "train"

  return(assignment)
}


# =============================================================================
# PRIMARY SPLITTING FUNCTION
# =============================================================================

#' Create a Line-Aware Stratified Train/Validation/Test Split
#'
#' Splits data at the LINE (genotype) level to prevent data leakage from
#' both spatial autocorrelation within plots AND genetic identity across
#' plots.  When the same soybean line appears in multiple plots (e.g.,
#' different spacings or replicated checks), ALL plots of that line are
#' assigned to the same split.  This ensures the model generalizes to
#' unseen genotypes, not just unseen plots of known genotypes.
#'
#' Falls back to plot-level splitting if there is no 'BC3_ID' column or
#' fewer than 3 genotypes.
#'
#' Stratification:
#'   - Line-level: Leaf_type x target_bin (Spacing varies within Line)
#'   - Plot-level fallback: Spacing x Leaf_type x target_bin
#'
#' ============================================================================
#' GENOTYPE-AWARE SPLITTING RATIONALE
#' ============================================================================
#' In breeding populations, the same genotype may be planted in multiple
#' plots (different row spacings, replicated checks).  If two plots of the
#' same genotype end up in train vs test, the model can partially memorize
#' genotype-specific spectral signatures, leading to overestimated R².
#' Splitting at the Line level prevents this.
#'
#' This extends the spatial CV principle (Roberts et al. 2017) to the
#' genetic hierarchy: observations are grouped by genotype, not just
#' by spatial proximity.
#'
#' Reference:
#'   Roberts, D.R. et al. (2017). "Cross-validation strategies for data
#'   with temporal, spatial, hierarchical, or phylogenetic structure."
#'   Ecography, 40(8), 913-929.
#' ============================================================================
#'
#' @param data       A data.frame with columns: Plot_ID, BC3_ID (optional),
#'                   Leaf_type, and the target variable.
#' @param target_var Character string: name of the target variable column.
#' @param config     Configuration list. Expected sub-elements:
#'   \describe{
#'     \item{config$splitting$train_prop}{Training proportion (default: 0.70)}
#'     \item{config$splitting$val_prop}{Validation proportion (default: 0.15)}
#'     \item{config$splitting$n_strata_bins}{Initial number of target bins
#'       for stratification (default: 4)}
#'     \item{config$splitting$min_per_stratum}{Minimum lines per stratum;
#'       bins are reduced adaptively if this is not met (default: 3)}
#'   }
#' @param seed       Integer random seed for reproducibility.
#' @return A list with elements:
#'   \describe{
#'     \item{train}{Data.frame of training observations}
#'     \item{val}{Data.frame of validation observations}
#'     \item{test}{Data.frame of test observations}
#'     \item{train_plots}{Character vector of training Plot_IDs}
#'     \item{val_plots}{Character vector of validation Plot_IDs}
#'     \item{test_plots}{Character vector of test Plot_IDs}
#'     \item{train_lines}{Character vector of training Line IDs}
#'     \item{val_lines}{Character vector of validation Line IDs}
#'     \item{test_lines}{Character vector of test Line IDs}
#'     \item{actual_proportions}{Named numeric vector with actual
#'       proportions (at the line level)}
#'   }
#' @export
create_plot_aware_split <- function(data, target_var, config, seed) {

  # --- Set seed for reproducibility ---
  set.seed(seed)

  # --- Exclude donor-parent checks before splitting ---------------------------
  if (exists("filter_donor_checks", mode = "function")) {
    data <- filter_donor_checks(data, config)
  }

  # --- Input validation ---
  if (!is.data.frame(data)) {
    stop("create_plot_aware_split: 'data' must be a data.frame", call. = FALSE)
  }

  # Plot_ID, Leaf_type and the target are required; BC3_ID (genotype) and
  # Spacing are optional
  required_cols <- c("Plot_ID", "Leaf_type", target_var)
  missing_cols  <- setdiff(required_cols, colnames(data))
  if (length(missing_cols) > 0L) {
    stop("create_plot_aware_split: missing required columns: ",
         paste(missing_cols, collapse = ", "), call. = FALSE)
  }
  if (!"BC3_ID" %in% colnames(data)) {
    message("create_plot_aware_split: 'BC3_ID' column not found. ",
            "Falling back to plot-level splitting.")
  }

  if (!is.character(target_var) || length(target_var) != 1L) {
    stop("create_plot_aware_split: 'target_var' must be a single string",
         call. = FALSE)
  }

  if (!is.numeric(data[[target_var]])) {
    stop("create_plot_aware_split: target variable '", target_var,
         "' must be numeric", call. = FALSE)
  }

  if (!is.numeric(seed) || length(seed) != 1L) {
    stop("create_plot_aware_split: 'seed' must be a single integer",
         call. = FALSE)
  }

  # --- Extract config with defaults ---
  train_prop      <- tryCatch(config$splitting$train_prop, error = function(e) 0.70)
  val_prop        <- tryCatch(config$splitting$val_prop,   error = function(e) 0.15)
  n_strata_bins   <- tryCatch(config$splitting$n_strata_bins,
                              error = function(e) 4L)
  min_per_stratum <- tryCatch(config$splitting$min_per_stratum,
                              error = function(e) 3L)

  if (is.null(train_prop))      train_prop      <- 0.70
  if (is.null(val_prop))        val_prop        <- 0.15
  if (is.null(n_strata_bins))   n_strata_bins   <- 4L
  if (is.null(min_per_stratum)) min_per_stratum <- 3L

  # Validate proportions (allow test_prop = 0 for 2-way train/val splits)
  test_prop <- 1.0 - train_prop - val_prop
  if (test_prop < -1e-9) {
    stop("create_plot_aware_split: train_prop + val_prop must be <= 1.0, got ",
         train_prop + val_prop, call. = FALSE)
  }
  test_prop <- max(0.0, test_prop)  # clamp floating-point noise

  # --- Build line/plot-level summary ---
  plot_summary <- .build_plot_summary(data, target_var)
  n_units <- nrow(plot_summary)  # lines (or plots in fallback)

  if (n_units < 3L) {
    stop("create_plot_aware_split: need at least 3 unique splitting units, got ",
         n_units, call. = FALSE)
  }

  # --- Adaptive stratification ---
  plot_summary <- .create_strata(plot_summary, n_strata_bins, min_per_stratum)

  # --- Stratified assignment ---
  plot_summary$split <- .stratified_assign(plot_summary, train_prop, val_prop)

  # --- Extract line IDs per split ---
  train_lines <- plot_summary$Line[plot_summary$split == "train"]
  val_lines   <- plot_summary$Line[plot_summary$split == "val"]
  test_lines  <- plot_summary$Line[plot_summary$split == "test"]

  # --- Map lines back to plot IDs ---
  # Each line may have multiple plots (different spacings, replicates)
  # The Plot_ID column in plot_summary is comma-separated when line-level
  .expand_plots <- function(line_ids) {
    plot_str <- plot_summary$Plot_ID[plot_summary$Line %in% line_ids]
    unique(unlist(strsplit(plot_str, ",")))
  }
  train_plots <- .expand_plots(train_lines)
  val_plots   <- .expand_plots(val_lines)
  test_plots  <- .expand_plots(test_lines)

  # --- Check zero overlap between splits ---
  validate_no_leakage(train_plots, val_plots, test_plots)

  # --- Also check no LINE leakage ---
  line_overlap_tv <- intersect(train_lines, val_lines)
  line_overlap_tt <- intersect(train_lines, test_lines)
  line_overlap_vt <- intersect(val_lines, test_lines)
  if (length(line_overlap_tv) + length(line_overlap_tt) +
      length(line_overlap_vt) > 0L) {
    stop("create_plot_aware_split: LINE LEAKAGE DETECTED. ",
         "Train-Val overlap: ", length(line_overlap_tv), " lines, ",
         "Train-Test overlap: ", length(line_overlap_tt), " lines, ",
         "Val-Test overlap: ", length(line_overlap_vt), " lines.",
         call. = FALSE)
  }

  # --- Split the observation-level data ---
  train_data <- data[data$Plot_ID %in% train_plots, , drop = FALSE]
  val_data   <- data[data$Plot_ID %in% val_plots,   , drop = FALSE]
  test_data  <- data[data$Plot_ID %in% test_plots,  , drop = FALSE]

  # --- Compute actual proportions ---
  total_plots <- length(train_plots) + length(val_plots) + length(test_plots)
  actual_props <- c(
    train = length(train_plots) / total_plots,
    val   = length(val_plots)   / total_plots,
    test  = length(test_plots)  / total_plots
  )

  # --- Warn if any split is empty ---
  if (length(train_plots) == 0L)
    warning("create_plot_aware_split: training set is empty!", call. = FALSE)
  if (length(val_plots) == 0L)
    warning("create_plot_aware_split: validation set is empty!", call. = FALSE)
  if (length(test_plots) == 0L && test_prop > 0.0)
    warning("create_plot_aware_split: test set is empty!", call. = FALSE)

  list(
    train              = train_data,
    val                = val_data,
    test               = test_data,
    train_plots        = train_plots,
    val_plots          = val_plots,
    test_plots         = test_plots,
    train_lines        = train_lines,
    val_lines          = val_lines,
    test_lines         = test_lines,
    splitting_unit     = if ("BC3_ID" %in% colnames(data) &&
                             !all(is.na(data$BC3_ID))) "BC3_ID" else "Plot_ID",
    actual_proportions = actual_props
  )
}


# =============================================================================
# K-FOLD SPLITTING FOR OOF STACKING
# =============================================================================

#' Create K-Fold Line-Aware Splits for Out-of-Fold (OOF) Predictions
#'
#' Splits data into K folds at the LINE (genotype) level, where each
#' fold is a disjoint set of Lines. It is used by the stacking pipeline of the
#' growth-stage mean (05) and whole-season (06) models to generate
#' out-of-fold (OOF) predictions.
#'
#' ============================================================================
#' STACKING / OOF PREDICTION NOTE
#' ============================================================================
#' Used for OOF stacking (Wolpert 1992).
#'
#' In stacking, base model predictions must be generated out-of-fold:
#' for each fold k, the base model is trained on all data EXCEPT fold k,
#' and predictions are made for fold k. These OOF predictions are then
#' used as features for the meta-learner. This prevents the meta-learner
#' from seeing overfitted training predictions.
#'
#' The folds MUST keep all plots of a line together to maintain the
#' independence of the outer train/val/test split.
#' ============================================================================
#'
#' @param data       A data.frame with columns: Plot_ID and the target
#'                   variable specified by \code{target_var}.
#' @param n_folds    Integer number of folds (e.g., 5).
#' @param target_var Character string: name of the target variable.
#' @param config     Configuration list (same structure as
#'                   \code{create_plot_aware_split}).
#' @param seed       Integer random seed for reproducibility.
#' @return A list of length \code{n_folds}, where each element is a list
#'   with:
#'   \describe{
#'     \item{train_idx}{Integer vector of row indices for training in
#'       this fold}
#'     \item{val_idx}{Integer vector of row indices for validation
#'       (the held-out fold)}
#'     \item{train_plots}{Character vector of training Plot_IDs}
#'     \item{val_plots}{Character vector of held-out Plot_IDs}
#'   }
#' @export
create_kfold_splits <- function(data, n_folds, target_var, config, seed) {

  # --- Set seed for reproducibility ---
  set.seed(seed)

  # --- Input validation ---
  if (!is.data.frame(data)) {
    stop("create_kfold_splits: 'data' must be a data.frame", call. = FALSE)
  }
  if (!is.numeric(n_folds) || length(n_folds) != 1L || n_folds < 2L) {
    stop("create_kfold_splits: 'n_folds' must be an integer >= 2",
         call. = FALSE)
  }
  n_folds <- as.integer(n_folds)

  required_cols <- c("Plot_ID", target_var)
  missing_cols  <- setdiff(required_cols, colnames(data))
  if (length(missing_cols) > 0L) {
    stop("create_kfold_splits: missing required columns: ",
         paste(missing_cols, collapse = ", "), call. = FALSE)
  }

  # --- Build line/plot-level summary ---
  plot_summary <- .build_plot_summary(data, target_var)
  n_units <- nrow(plot_summary)  # lines (or plots in fallback)

  if (n_units < n_folds) {
    stop("create_kfold_splits: need at least ", n_folds,
         " unique splitting units for ", n_folds, "-fold CV, got ", n_units,
         call. = FALSE)
  }

  # --- Stratified fold assignment ---
  # Use adaptive binning for stratification
  n_strata_bins   <- tryCatch(config$splitting$n_strata_bins,
                              error = function(e) 4L)
  min_per_stratum <- tryCatch(config$splitting$min_per_stratum,
                              error = function(e) 3L)
  if (is.null(n_strata_bins))   n_strata_bins   <- 4L
  if (is.null(min_per_stratum)) min_per_stratum <- 3L

  # Check if Spacing and Leaf_type columns exist; if not, use target only
  has_design <- all(c("Spacing", "Leaf_type") %in% colnames(data))

  if (has_design) {
    plot_summary <- .create_strata(plot_summary, n_strata_bins,
                                   min_per_stratum)
  } else {
    # Target-only stratification
    if (n_strata_bins > 1L) {
      breaks <- quantile(plot_summary$target_median,
                         probs = seq(0, 1, length.out = n_strata_bins + 1L),
                         na.rm = TRUE)
      breaks <- unique(breaks)
      if (length(breaks) >= 2L) {
        plot_summary$stratum <- as.character(
          cut(plot_summary$target_median, breaks = breaks,
              include.lowest = TRUE)
        )
      } else {
        plot_summary$stratum <- "all"
      }
    } else {
      plot_summary$stratum <- "all"
    }
  }

  # Assign folds within each stratum using round-robin
  plot_summary$fold <- NA_integer_

  strata <- unique(plot_summary$stratum)
  for (s in strata) {
    idx <- which(plot_summary$stratum == s)
    ns  <- length(idx)
    # Shuffle within stratum
    shuffled <- sample(idx)
    # Assign folds in round-robin fashion
    fold_assignments <- rep(seq_len(n_folds), length.out = ns)
    plot_summary$fold[shuffled] <- fold_assignments
  }

  # --- Helper to expand Line -> Plot_IDs ---
  .expand_plots_kfold <- function(line_ids) {
    plot_str <- plot_summary$Plot_ID[plot_summary$Line %in% line_ids]
    unique(unlist(strsplit(plot_str, ",")))
  }

  # --- Build fold index lists ---
  fold_list <- vector("list", n_folds)

  for (k in seq_len(n_folds)) {
    val_line_ids   <- plot_summary$Line[plot_summary$fold == k]
    train_line_ids <- plot_summary$Line[plot_summary$fold != k]

    # Map lines to plot IDs, then to row indices
    val_plot_ids   <- .expand_plots_kfold(val_line_ids)
    train_plot_ids <- .expand_plots_kfold(train_line_ids)

    val_idx   <- which(data$Plot_ID %in% val_plot_ids)
    train_idx <- which(data$Plot_ID %in% train_plot_ids)

    fold_list[[k]] <- list(
      train_idx   = train_idx,
      val_idx     = val_idx,
      train_plots = train_plot_ids,
      val_plots   = val_plot_ids,
      train_lines = train_line_ids,
      val_lines   = val_line_ids
    )
  }

  # --- Check no line appears in multiple folds ---
  all_val_lines <- unlist(lapply(fold_list, function(f) f$val_lines))
  if (length(all_val_lines) != length(unique(all_val_lines))) {
    dup <- all_val_lines[duplicated(all_val_lines)]
    stop("create_kfold_splits: INTERNAL ERROR -- lines appear in ",
         "multiple folds: ", paste(utils::head(dup, 5), collapse = ", "),
         call. = FALSE)
  }

  # --- Check no plot appears in multiple folds ---
  all_val_plots <- unlist(lapply(fold_list, function(f) f$val_plots))
  if (length(all_val_plots) != length(unique(all_val_plots))) {
    dup <- all_val_plots[duplicated(all_val_plots)]
    stop("create_kfold_splits: INTERNAL ERROR -- plots appear in ",
         "multiple folds: ", paste(utils::head(dup, 5), collapse = ", "),
         call. = FALSE)
  }

  # Check all units are covered
  if (length(all_val_lines) != n_units) {
    warning("create_kfold_splits: not all splitting units assigned to folds. ",
            "Assigned: ", length(all_val_lines), ", Total: ", n_units,
            call. = FALSE)
  }

  return(fold_list)
}


# =============================================================================
# LEAKAGE VALIDATION
# =============================================================================

#' Validate That No Data Leakage Exists Between Splits
#'
#' Asserts pairwise disjointness of train, validation, and test Plot_ID
#' sets. Calls \code{stop()} with an informative message if any overlap
#' is detected.
#'
#' @param train_ids Character or numeric vector of training Plot_IDs.
#' @param val_ids   Character or numeric vector of validation Plot_IDs.
#' @param test_ids  Character or numeric vector of test Plot_IDs.
#' @return Invisible TRUE if validation passes. Throws an error otherwise.
#' @export
validate_no_leakage <- function(train_ids, val_ids, test_ids) {

  # Convert to character for uniform comparison
  train_ids <- as.character(train_ids)
  val_ids   <- as.character(val_ids)
  test_ids  <- as.character(test_ids)

  # --- Check pairwise disjointness ---

  # Train vs Validation
  overlap_tv <- intersect(train_ids, val_ids)
  if (length(overlap_tv) > 0L) {
    stop("DATA LEAKAGE DETECTED: ", length(overlap_tv),
         " Plot_ID(s) appear in BOTH train and validation sets: ",
         paste(utils::head(overlap_tv, 10), collapse = ", "),
         if (length(overlap_tv) > 10) " ..." else "",
         call. = FALSE)
  }

  # Train vs Test
  overlap_tt <- intersect(train_ids, test_ids)
  if (length(overlap_tt) > 0L) {
    stop("DATA LEAKAGE DETECTED: ", length(overlap_tt),
         " Plot_ID(s) appear in BOTH train and test sets: ",
         paste(utils::head(overlap_tt, 10), collapse = ", "),
         if (length(overlap_tt) > 10) " ..." else "",
         call. = FALSE)
  }

  # Validation vs Test
  overlap_vt <- intersect(val_ids, test_ids)
  if (length(overlap_vt) > 0L) {
    stop("DATA LEAKAGE DETECTED: ", length(overlap_vt),
         " Plot_ID(s) appear in BOTH validation and test sets: ",
         paste(utils::head(overlap_vt, 10), collapse = ", "),
         if (length(overlap_vt) > 10) " ..." else "",
         call. = FALSE)
  }

  invisible(TRUE)
}


# =============================================================================
# create_cv_foldids()
# =============================================================================
#' Create stratified K-fold cross-validation fold assignments.
#'
#' Divides observations into K folds with approximately balanced target
#' distribution per fold (quantile-based stratification).  Used for
#' CV-based hyperparameter tuning within the training set.
#'
#' @param y_train Numeric vector of target values.
#' @param n_folds Integer. Number of CV folds (default 5).
#' @param seed Integer or NULL. Random seed for reproducibility.
#' @return A list with:
#'   \item{foldid}{Integer vector of length n, values 1..K (for cv.glmnet)}
#'   \item{fold_list}{List of K integer vectors of row indices (for xgb.cv)}

create_cv_foldids <- function(y_train, n_folds = 5L, seed = NULL) {

  n <- length(y_train)
  n_folds <- as.integer(n_folds)

  if (n_folds < 2L || n_folds > n) {
    stop("create_cv_foldids: n_folds must be between 2 and length(y_train).",
         call. = FALSE)
  }

  if (!is.null(seed)) set.seed(seed)

  # --- Stratified assignment via target quantile bins -------------------------
  n_bins <- min(5L, n_folds)
  breaks <- quantile(y_train, probs = seq(0, 1, length.out = n_bins + 1L),
                     na.rm = TRUE)
  # Make breaks unique to avoid cut() errors on constant or near-constant data
  breaks <- unique(breaks)
  if (length(breaks) < 2L) {
    # Target is constant — just do random assignment
    bins <- rep(1L, n)
  } else {
    bins <- as.integer(cut(y_train, breaks = breaks, include.lowest = TRUE,
                           labels = FALSE))
    bins[is.na(bins)] <- 1L
  }

  # --- Assign fold IDs within each stratum ------------------------------------
  foldid <- integer(n)
  for (b in unique(bins)) {
    idx <- which(bins == b)
    shuffled <- sample(idx)
    foldid[shuffled] <- rep_len(seq_len(n_folds), length(shuffled))
  }

  # --- Build fold_list (list of index vectors per fold) -----------------------
  fold_list <- lapply(seq_len(n_folds), function(k) which(foldid == k))

  list(foldid = foldid, fold_list = fold_list)
}


###############################################################################
# END OF utils_splitting.R
###############################################################################
