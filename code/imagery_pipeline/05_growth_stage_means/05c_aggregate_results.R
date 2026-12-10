#!/usr/bin/env Rscript
###############################################################################
#                                                                             #
#   05c_aggregate_results.R                                                   #
#   Soybean Remote Sensing Pipeline -- Growth-stage mean models: aggregation  #
#                                                                             #
#   Loads all result files of the growth-stage mean models,                   #
#   creates summary tables comparing stacking performance vs individual       #
#   base models, and compares UAV vs Satellite vs Combined platforms.         #
#                                                                             #
#   Outputs (in outputs/growth_stage_means/):                                 #
#     growth_stage_means_stacking_comparison.csv                              #
#       -- Stacked ensembles vs the best single model per                     #
#          location x platform x target, with mean/sd/CI across reps.         #
#                                                                             #
#     growth_stage_means_platform_comparison.csv                              #
#       -- UAV vs Satellite vs Combined R2 per location x target.             #
#                                                                             #
#     growth_stage_means_base_model_contributions.csv                         #
#       -- Meta-learner weights/importance for each base model,               #
#          showing which base models contribute most to the ensemble.         #
#                                                                             #
#     growth_stage_means_metrics_summary.csv                                  #
#       -- All per-rep metrics (raw repetition-level data).                   #
#                                                                             #
#     growth_stage_means_all_results.rds / .csv                               #
#       -- Master results table (stacking_summary).                           #
#                                                                             #
#   Author:  Bishal G. Tamang                                                 #
#                                                                             #
###############################################################################


# =============================================================================
# 1. SETUP
# =============================================================================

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
  stop("Cannot locate project root.", call. = FALSE)
}

source(file.path(PROJECT_ROOT, "config", "packages.R"))
source(file.path(PROJECT_ROOT, "config", "config.R"))
source(file.path(PROJECT_ROOT, "R", "utils_common.R"))
source_utilities(PROJECT_ROOT)
load_packages(verbose = FALSE, exclude_groups = "spatial")


# =============================================================================
# 2. FIND RESULT FILES
# =============================================================================

growth_stage_means_dir <- CONFIG$paths$outputs_growth_stage_means
if (!dir.exists(growth_stage_means_dir)) {
  stop("Growth-stage mean output directory not found: ", growth_stage_means_dir, call. = FALSE)
}

log_dir  <- CONFIG$paths$outputs_logs
ensure_dir(log_dir)
log_file <- file.path(log_dir, "growth_stage_means_aggregation.log")

log_msg("=== Growth-stage mean models: results aggregation ===", log_file = log_file)

# Find all growth-stage mean result files
# Pattern 1: per-platform pipeline results (*_results.rds)
integrated_files <- list.files(growth_stage_means_dir,
                                pattern = "_results\\.rds$",
                                full.names = TRUE)

# Pattern 2: separate meta-learner results (*_meta_results.rds)
meta_files <- list.files(growth_stage_means_dir,
                          pattern = "_meta_results\\.rds$",
                          full.names = TRUE)

# Pattern 3: per-dataset comparison CSVs (*_stacking_comparison.csv)
comparison_csvs <- list.files(growth_stage_means_dir,
                               pattern = "_stacking_comparison\\.csv$",
                               full.names = TRUE)

log_msg(paste0("Found: ", length(integrated_files), " per-platform results, ",
                length(meta_files), " meta results, ",
                length(comparison_csvs), " comparison CSVs."),
        log_file = log_file)


# =============================================================================
# 3. LOAD AND AGGREGATE COMPARISON DATA
# =============================================================================

# Strategy: prefer per-dataset comparison CSVs (already formatted).
# If those don't exist, load from RDS files.

all_comparisons <- list()

# --- Load from existing CSVs ---
if (length(comparison_csvs) > 0L) {
  for (csv_file in comparison_csvs) {
    tryCatch({
      df <- utils::read.csv(csv_file, stringsAsFactors = FALSE)
      all_comparisons <- c(all_comparisons, list(df))
      log_msg(paste0("Loaded comparison: ", basename(csv_file),
                      " (", nrow(df), " rows)"),
              log_file = log_file)
    }, error = function(e) {
      log_msg(paste0("Failed to load ", basename(csv_file), ": ",
                      conditionMessage(e)),
              level = "WARN", log_file = log_file)
    })
  }
}

# --- Load from integrated RDS files ---
if (length(integrated_files) > 0L) {
  for (rds_file in integrated_files) {
    tryCatch({
      results <- readRDS(rds_file)
      if (!is.null(results$summary)) {
        df <- results$summary
        if (!"dataset" %in% colnames(df)) {
          df$dataset <- results$dataset_name
        }
        if (!"target" %in% colnames(df)) {
          df$target <- results$target_var
        }
        all_comparisons <- c(all_comparisons, list(df))
        log_msg(paste0("Loaded integrated: ", basename(rds_file),
                        " (", nrow(df), " rows)"),
                log_file = log_file)
      }
    }, error = function(e) {
      log_msg(paste0("Failed to load ", basename(rds_file), ": ",
                      conditionMessage(e)),
              level = "WARN", log_file = log_file)
    })
  }
}

if (length(all_comparisons) == 0L) {
  log_msg("No growth-stage mean results found to aggregate.", level = "ERROR",
          log_file = log_file)
  stop("No growth-stage mean results found to aggregate.", call. = FALSE)
}

# Combine all comparison data
# rbind that handles mismatched columns
all_col_names <- unique(unlist(lapply(all_comparisons, colnames)))
comparison_df <- do.call(rbind, lapply(all_comparisons, function(df) {
  missing_cols <- setdiff(all_col_names, colnames(df))
  for (mc in missing_cols) df[[mc]] <- NA
  df[, all_col_names, drop = FALSE]
}))
rownames(comparison_df) <- NULL

# --- Parse location and platform from dataset name ---
# Dataset names follow the pattern: {location}_{platform}
# e.g., SF_UAV, EF_Satellite, SF_Combined
if (!"location" %in% colnames(comparison_df)) {
  comparison_df$location <- sub("_.*$", "", comparison_df$dataset)
}
if (!"platform" %in% colnames(comparison_df)) {
  comparison_df$platform <- sub("^[^_]+_", "", comparison_df$dataset)
}

log_msg(paste0("Combined comparison data: ", nrow(comparison_df),
                " rows across ",
                length(unique(comparison_df$location)), " locations, ",
                length(unique(comparison_df$platform)), " platforms, ",
                length(unique(comparison_df$target)), " targets."),
        log_file = log_file)


# =============================================================================
# 4. CREATE SUMMARY TABLE: STACKING COMPARISON
# =============================================================================
# Compare each stacked ensemble with the best individual model per
# location x platform x target

ci_level <- CONFIG$ci$confidence_level %||% 0.95
alpha    <- 1.0 - ci_level

# Identify meta-learner R2 columns
meta_types <- CONFIG$meta_modeling$meta_learners %||% c("ridge", "rf")
r2_cols  <- paste0("stacked_", meta_types, "_R2")
rmse_cols <- paste0("stacked_", meta_types, "_RMSE")

# Group by dataset x target (location and platform are 1:1 with dataset)
groups <- unique(comparison_df[, c("dataset", "target", "location", "platform"),
                                drop = FALSE])

stacking_summary_rows <- list()

for (i in seq_len(nrow(groups))) {
  ds   <- groups$dataset[i]
  tg   <- groups$target[i]
  loc  <- groups$location[i]
  plat <- groups$platform[i]

  subset_df <- comparison_df[comparison_df$dataset == ds &
                               comparison_df$target == tg, , drop = FALSE]
  n_reps_avail <- nrow(subset_df)

  if (n_reps_avail < 2L) {
    log_msg(paste0("Skipping ", ds, "/", tg,
                    ": only ", n_reps_avail, " rep(s)."),
            level = "WARN", log_file = log_file)
    next
  }

  # --- Best individual model ---
  indiv_r2 <- subset_df$best_individual_R2
  valid_indiv <- !is.na(indiv_r2)

  if (sum(valid_indiv) >= 2L) {
    indiv_vals <- indiv_r2[valid_indiv]
    stacking_summary_rows <- c(stacking_summary_rows, list(data.frame(
      location  = loc,
      platform  = plat,
      dataset   = ds,
      target    = tg,
      method    = "best_individual",
      metric    = "R2",
      mean      = mean(indiv_vals),
      sd        = sd(indiv_vals),
      ci_lower  = as.numeric(quantile(indiv_vals, probs = alpha / 2)),
      ci_upper  = as.numeric(quantile(indiv_vals, probs = 1 - alpha / 2)),
      n_reps    = length(indiv_vals),
      stringsAsFactors = FALSE
    )))
  }

  # --- Each meta-learner type ---
  for (mt in meta_types) {
    r2_col <- paste0("stacked_", mt, "_R2")
    if (!r2_col %in% colnames(subset_df)) next

    stacked_r2 <- subset_df[[r2_col]]
    valid_stacked <- !is.na(stacked_r2)

    if (sum(valid_stacked) >= 2L) {
      vals <- stacked_r2[valid_stacked]
      stacking_summary_rows <- c(stacking_summary_rows, list(data.frame(
        location  = loc,
        platform  = plat,
        dataset   = ds,
        target    = tg,
        method    = paste0("stacking_", mt),
        metric    = "R2",
        mean      = mean(vals),
        sd        = sd(vals),
        ci_lower  = as.numeric(quantile(vals, probs = alpha / 2)),
        ci_upper  = as.numeric(quantile(vals, probs = 1 - alpha / 2)),
        n_reps    = length(vals),
        stringsAsFactors = FALSE
      )))
    }

    # RMSE
    rmse_col <- paste0("stacked_", mt, "_RMSE")
    if (rmse_col %in% colnames(subset_df)) {
      stacked_rmse <- subset_df[[rmse_col]]
      valid_rmse <- !is.na(stacked_rmse)
      if (sum(valid_rmse) >= 2L) {
        vals <- stacked_rmse[valid_rmse]
        stacking_summary_rows <- c(stacking_summary_rows, list(data.frame(
          location  = loc,
          platform  = plat,
          dataset   = ds,
          target    = tg,
          method    = paste0("stacking_", mt),
          metric    = "RMSE",
          mean      = mean(vals),
          sd        = sd(vals),
          ci_lower  = as.numeric(quantile(vals, probs = alpha / 2)),
          ci_upper  = as.numeric(quantile(vals, probs = 1 - alpha / 2)),
          n_reps    = length(vals),
          stringsAsFactors = FALSE
        )))
      }
    }

    # Delta R2 (stacking improvement over best individual)
    if (sum(valid_stacked & valid_indiv) >= 2L) {
      delta_r2 <- stacked_r2[valid_stacked & valid_indiv] -
                  indiv_r2[valid_stacked & valid_indiv]
      stacking_summary_rows <- c(stacking_summary_rows, list(data.frame(
        location  = loc,
        platform  = plat,
        dataset   = ds,
        target    = tg,
        method    = paste0("delta_", mt, "_vs_best"),
        metric    = "delta_R2",
        mean      = mean(delta_r2),
        sd        = sd(delta_r2),
        ci_lower  = as.numeric(quantile(delta_r2, probs = alpha / 2)),
        ci_upper  = as.numeric(quantile(delta_r2, probs = 1 - alpha / 2)),
        n_reps    = length(delta_r2),
        stringsAsFactors = FALSE
      )))
    }
  }
}

if (length(stacking_summary_rows) > 0L) {
  stacking_summary <- do.call(rbind, stacking_summary_rows)
  rownames(stacking_summary) <- NULL
} else {
  stacking_summary <- data.frame(
    location = character(0), platform = character(0),
    dataset = character(0), target = character(0),
    method = character(0), metric = character(0),
    mean = numeric(0), sd = numeric(0),
    ci_lower = numeric(0), ci_upper = numeric(0),
    n_reps = integer(0), stringsAsFactors = FALSE
  )
}


# =============================================================================
# 4b. PLATFORM COMPARISON TABLE
# =============================================================================
# Create a summary comparing UAV vs Satellite vs Combined for each
# location x target.  Uses the best meta-learner's R2.

platform_comp_rows <- list()

if (nrow(stacking_summary) > 0L) {
  r2_stacking <- stacking_summary[stacking_summary$metric == "R2" &
                                    grepl("^stacking_", stacking_summary$method),
                                  , drop = FALSE]

  for (loc in unique(r2_stacking$location)) {
    for (tg in unique(r2_stacking$target[r2_stacking$location == loc])) {
      sub <- r2_stacking[r2_stacking$location == loc &
                          r2_stacking$target == tg, , drop = FALSE]
      if (nrow(sub) == 0L) next

      # For each platform, pick the best meta-learner R2
      for (plat in unique(sub$platform)) {
        plat_sub <- sub[sub$platform == plat, , drop = FALSE]
        if (nrow(plat_sub) == 0L) next
        best_idx <- which.max(plat_sub$mean)

        platform_comp_rows <- c(platform_comp_rows, list(data.frame(
          location     = loc,
          target       = tg,
          platform     = plat,
          best_method  = plat_sub$method[best_idx],
          mean_R2      = plat_sub$mean[best_idx],
          sd_R2        = plat_sub$sd[best_idx],
          ci_lower     = plat_sub$ci_lower[best_idx],
          ci_upper     = plat_sub$ci_upper[best_idx],
          n_reps       = plat_sub$n_reps[best_idx],
          stringsAsFactors = FALSE
        )))
      }
    }
  }
}

if (length(platform_comp_rows) > 0L) {
  platform_comparison <- do.call(rbind, platform_comp_rows)
  rownames(platform_comparison) <- NULL

  # Add rank within each location x target
  platform_comparison$rank <- ave(
    -platform_comparison$mean_R2,
    platform_comparison$location, platform_comparison$target,
    FUN = rank
  )
} else {
  platform_comparison <- data.frame(stringsAsFactors = FALSE)
}


# =============================================================================
# 5. LOAD AND AGGREGATE BASE MODEL CONTRIBUTIONS
# =============================================================================

contribution_files <- list.files(growth_stage_means_dir,
                                  pattern = "_contributions_.*\\.csv$",
                                  full.names = TRUE)

all_contributions <- list()

if (length(contribution_files) > 0L) {
  for (csv_file in contribution_files) {
    tryCatch({
      df <- utils::read.csv(csv_file, stringsAsFactors = FALSE)
      all_contributions <- c(all_contributions, list(df))
    }, error = function(e) {
      log_msg(paste0("Failed to load contributions: ", basename(csv_file)),
              level = "WARN", log_file = log_file)
    })
  }
}

# Also extract from integrated RDS files
if (length(integrated_files) > 0L) {
  for (rds_file in integrated_files) {
    tryCatch({
      results <- readRDS(rds_file)
      if (!is.null(results$base_model_contributions)) {
        for (mt in names(results$base_model_contributions)) {
          df <- results$base_model_contributions[[mt]]
          if (!is.null(df)) {
            df$meta_learner <- mt
            df$dataset      <- results$dataset_name
            df$target       <- results$target_var
            all_contributions <- c(all_contributions, list(df))
          }
        }
      }
    }, error = function(e) {
      log_msg(paste0("Failed to extract contributions from ",
                      basename(rds_file)),
              level = "WARN", log_file = log_file)
    })
  }
}

if (length(all_contributions) > 0L) {
  all_contrib_cols <- unique(unlist(lapply(all_contributions, colnames)))
  contributions_df <- do.call(rbind, lapply(all_contributions, function(df) {
    missing_cols <- setdiff(all_contrib_cols, colnames(df))
    for (mc in missing_cols) df[[mc]] <- NA
    df[, all_contrib_cols, drop = FALSE]
  }))
  rownames(contributions_df) <- NULL

  # Parse location and platform from dataset name
  if (!"location" %in% colnames(contributions_df) &&
      "dataset" %in% colnames(contributions_df)) {
    contributions_df$location <- sub("_.*$", "", contributions_df$dataset)
    contributions_df$platform <- sub("^[^_]+_", "", contributions_df$dataset)
  }
} else {
  contributions_df <- data.frame(stringsAsFactors = FALSE)
  log_msg("No base model contribution data found.", level = "WARN",
          log_file = log_file)
}


# =============================================================================
# 6. SAVE AGGREGATED OUTPUTS
# =============================================================================

# --- Stacking comparison ---
stacking_csv <- file.path(growth_stage_means_dir, "growth_stage_means_stacking_comparison.csv")
tryCatch({
  utils::write.csv(stacking_summary, file = stacking_csv, row.names = FALSE)
  log_msg(paste0("Saved: ", stacking_csv, " (", nrow(stacking_summary),
                  " rows)"),
          log_file = log_file)
}, error = function(e) {
  log_msg(paste0("Failed to save stacking comparison: ",
                  conditionMessage(e)),
          level = "ERROR", log_file = log_file)
})

# --- Platform comparison ---
if (nrow(platform_comparison) > 0L) {
  platform_csv <- file.path(growth_stage_means_dir, "growth_stage_means_platform_comparison.csv")
  tryCatch({
    utils::write.csv(platform_comparison, file = platform_csv,
                      row.names = FALSE)
    log_msg(paste0("Saved: ", platform_csv, " (", nrow(platform_comparison),
                    " rows)"),
            log_file = log_file)
  }, error = function(e) {
    log_msg(paste0("Failed to save platform comparison: ",
                    conditionMessage(e)),
            level = "ERROR", log_file = log_file)
  })
}

# --- Base model contributions ---
if (nrow(contributions_df) > 0L) {
  contrib_csv <- file.path(growth_stage_means_dir, "growth_stage_means_base_model_contributions.csv")
  tryCatch({
    utils::write.csv(contributions_df, file = contrib_csv, row.names = FALSE)
    log_msg(paste0("Saved: ", contrib_csv, " (", nrow(contributions_df),
                    " rows)"),
            log_file = log_file)
  }, error = function(e) {
    log_msg(paste0("Failed to save contributions: ", conditionMessage(e)),
            level = "ERROR", log_file = log_file)
  })
}

# --- All per-rep metrics ---
metrics_csv <- file.path(growth_stage_means_dir, "growth_stage_means_metrics_summary.csv")
tryCatch({
  utils::write.csv(comparison_df, file = metrics_csv, row.names = FALSE)
  log_msg(paste0("Saved: ", metrics_csv, " (", nrow(comparison_df),
                  " rows)"),
          log_file = log_file)
}, error = function(e) {
  log_msg(paste0("Failed to save metrics summary: ", conditionMessage(e)),
          level = "ERROR", log_file = log_file)
})


# =============================================================================
# 7. PRINT SUMMARY TO CONSOLE
# =============================================================================

log_msg("", log_file = log_file)
log_msg("============================================================",
        log_file = log_file)
log_msg("  GROWTH-STAGE MEAN STACKING COMPARISON SUMMARY", log_file = log_file)
log_msg("============================================================",
        log_file = log_file)

if (nrow(stacking_summary) > 0L) {
  # Print R2 comparison for each location x platform x target
  r2_rows <- stacking_summary[stacking_summary$metric == "R2", , drop = FALSE]
  if (nrow(r2_rows) > 0L) {
    for (i in seq_len(nrow(r2_rows))) {
      row <- r2_rows[i, ]
      log_msg(paste0("  ", row$location, " | ", row$platform,
                      " | ", row$target,
                      " | ", row$method,
                      " | R2 = ", sprintf("%.4f", row$mean),
                      " +/- ", sprintf("%.4f", row$sd),
                      " [", sprintf("%.4f", row$ci_lower),
                      ", ", sprintf("%.4f", row$ci_upper), "]",
                      " (n=", row$n_reps, ")"),
              log_file = log_file)
    }
  }

  # Print delta R2 (stacking benefit)
  delta_rows <- stacking_summary[stacking_summary$metric == "delta_R2",
                                  , drop = FALSE]
  if (nrow(delta_rows) > 0L) {
    log_msg("", log_file = log_file)
    log_msg("  STACKING BENEFIT (delta R2):", log_file = log_file)
    for (i in seq_len(nrow(delta_rows))) {
      row <- delta_rows[i, ]
      benefit <- if (row$mean > 0) "IMPROVED" else "NO BENEFIT"
      log_msg(paste0("  ", row$location, " | ", row$platform,
                      " | ", row$target,
                      " | ", row$method,
                      " | delta = ", sprintf("%.4f", row$mean),
                      " [", sprintf("%.4f", row$ci_lower),
                      ", ", sprintf("%.4f", row$ci_upper), "]",
                      " --> ", benefit),
              log_file = log_file)
    }
  }
} else {
  log_msg("  No summary data available.", level = "WARN", log_file = log_file)
}

# --- Platform comparison summary ---
if (nrow(platform_comparison) > 0L) {
  log_msg("", log_file = log_file)
  log_msg("  PLATFORM COMPARISON (best stacking R2 per platform):",
          log_file = log_file)
  for (i in seq_len(nrow(platform_comparison))) {
    row <- platform_comparison[i, ]
    rank_str <- if (row$rank == 1) " ** BEST **" else ""
    log_msg(paste0("  ", row$location, " | ", row$target,
                    " | ", row$platform,
                    " | R2 = ", sprintf("%.4f", row$mean_R2),
                    " +/- ", sprintf("%.4f", row$sd_R2),
                    rank_str),
            log_file = log_file)
  }
}


# =============================================================================
# 8. SAVE MASTER RESULTS TABLE
# =============================================================================
# One growth_stage_means_all_results.rds / .csv file holds the stacking comparison
# table as the master results table.

master_table <- stacking_summary

master_rds <- file.path(growth_stage_means_dir, "growth_stage_means_all_results.rds")
master_csv <- file.path(growth_stage_means_dir, "growth_stage_means_all_results.csv")

tryCatch({
  saveRDS(master_table, file = master_rds)
  log_msg(paste0("Saved master results RDS: ", master_rds), log_file = log_file)
}, error = function(e) {
  log_msg(paste0("Failed to save master RDS: ", conditionMessage(e)),
          level = "ERROR", log_file = log_file)
})

tryCatch({
  utils::write.csv(master_table, file = master_csv, row.names = FALSE)
  log_msg(paste0("Saved master results CSV: ", master_csv), log_file = log_file)
}, error = function(e) {
  log_msg(paste0("Failed to save master CSV: ", conditionMessage(e)),
          level = "ERROR", log_file = log_file)
})


log_msg("============================================================",
        log_file = log_file)
log_msg("=== Growth-stage mean models: aggregation complete ===", log_file = log_file)


###############################################################################
# END OF 05c_aggregate_results.R
###############################################################################
