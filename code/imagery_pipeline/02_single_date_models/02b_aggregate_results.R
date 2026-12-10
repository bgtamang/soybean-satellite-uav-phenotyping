#!/usr/bin/env Rscript
###############################################################################
#
#   02b_aggregate_results.R
#   Single-date models: aggregation of the single-flight results
#
#   Combines all per-flight RDS result files into:
#     - single_date_temporal_curve.csv   (master table, sorted by DAP)
#     - single_date_best_flights.csv     (best timepoint per dataset x target)
#
#   Run after all single-date modeling tasks complete.
#
#   Author:  Bishal G. Tamang
#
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

if (nchar(Sys.getenv("SLURM_JOB_ID", unset = "")) > 0L) {
  source(file.path(PROJECT_ROOT, "config", "config_hpc.R"))
}

source(file.path(PROJECT_ROOT, "R", "utils_common.R"))
source_utilities(PROJECT_ROOT)
load_packages(verbose = FALSE, exclude_groups = "spatial")

log_msg("=== Single-date models: results aggregation ===")


# =============================================================================
# 2. FIND RDS FILES
# =============================================================================

single_date_dir <- file.path(CONFIG$paths$outputs, "single_date")

rds_files <- list.files(single_date_dir, pattern = "_results\\.rds$",
                         full.names = TRUE, recursive = FALSE)

# Exclude checkpoint files
rds_files <- rds_files[!grepl("checkpoint", basename(rds_files))]

if (length(rds_files) == 0L) {
  stop("No single-date RDS result files found in: ", single_date_dir,
       call. = FALSE)
}

log_msg(paste0("Found ", length(rds_files), " result files."))


# =============================================================================
# 3. LOAD AND COMBINE METRICS
# =============================================================================

master_rows <- list()

for (rds_path in rds_files) {

  results <- tryCatch(readRDS(rds_path), error = function(e) {
    log_msg(paste0("Failed to read ", basename(rds_path), ": ",
                    conditionMessage(e)), level = "WARN")
    NULL
  })

  if (is.null(results)) next

  dataset_name <- results$dataset_name %||% "unknown"
  target_var   <- results$target_var   %||% "unknown"

  # Parse dataset and timepoint from dataset_name (e.g., "SF_UAV_TP05")
  parts <- strsplit(dataset_name, "_")[[1L]]
  if (length(parts) >= 3L) {
    dataset_base <- paste(parts[1:2], collapse = "_")
    timepoint    <- paste(parts[3:length(parts)], collapse = "_")
  } else {
    dataset_base <- dataset_name
    timepoint    <- "unknown"
  }

  # Extract flight metadata
  fm <- results$flight_metadata
  dap              <- if (!is.null(fm$median_dap)) fm$median_dap else NA_real_
  acquisition_date <- if (!is.null(fm$acquisition_date)) fm$acquisition_date else NA_character_
  growth_stage     <- if (!is.null(fm$growth_stage)) fm$growth_stage else NA_character_
  n_plots          <- if (!is.null(fm$n_plots)) fm$n_plots else NA_integer_
  n_features       <- if (!is.null(fm$n_features)) fm$n_features else NA_integer_

  for (model_name in names(results$model_results)) {
    mr <- results$model_results[[model_name]]
    if (is.null(mr)) next

    # mr: data.frame with columns: metric, mean, sd, ci_lower, ci_upper, n_reps
    wide_row <- data.frame(
      dataset          = dataset_base,
      timepoint        = timepoint,
      dap              = dap,
      acquisition_date = acquisition_date,
      growth_stage     = growth_stage,
      target           = target_var,
      model            = model_name,
      n_plots          = n_plots,
      n_features       = n_features,
      stringsAsFactors = FALSE
    )

    for (row_i in seq_len(nrow(mr))) {
      m_name <- mr$metric[row_i]
      wide_row[[paste0(m_name, "_mean")]]     <- mr$mean[row_i]
      wide_row[[paste0(m_name, "_sd")]]       <- mr$sd[row_i]
      wide_row[[paste0(m_name, "_ci_lower")]] <- mr$ci_lower[row_i]
      wide_row[[paste0(m_name, "_ci_upper")]] <- mr$ci_upper[row_i]
    }

    wide_row$n_reps         <- mr$n_reps[1L]
    wide_row$total_time_sec <- results$total_time_seconds %||% NA_real_
    wide_row$source_file    <- basename(rds_path)

    master_rows <- c(master_rows, list(wide_row))
  }
}

if (length(master_rows) == 0L) {
  stop("No valid model results extracted.", call. = FALSE)
}

# Combine rows
all_col_names <- unique(unlist(lapply(master_rows, colnames)))
master_table <- do.call(rbind, lapply(master_rows, function(row) {
  missing_cols <- setdiff(all_col_names, colnames(row))
  for (mc in missing_cols) row[[mc]] <- NA
  row[, all_col_names, drop = FALSE]
}))
rownames(master_table) <- NULL

# Sort by dataset, target, DAP (numeric), model
master_table <- master_table[
  order(master_table$dataset, master_table$target,
        master_table$dap, master_table$model), ]

log_msg(paste0("Combined: ", nrow(master_table), " rows (",
                length(unique(master_table$dataset)), " datasets, ",
                length(unique(master_table$timepoint)), " timepoints, ",
                length(unique(master_table$target)), " targets, ",
                length(unique(master_table$model)), " models)"))


# =============================================================================
# 4. SAVE TEMPORAL CURVE TABLE
# =============================================================================

curve_csv <- file.path(single_date_dir, "single_date_temporal_curve.csv")
utils::write.csv(master_table, file = curve_csv, row.names = FALSE)
log_msg(paste0("Saved: ", curve_csv))

curve_rds <- file.path(single_date_dir, "single_date_temporal_curve.rds")
saveRDS(master_table, file = curve_rds)


# =============================================================================
# 5. BUILD BEST-FLIGHT TABLE
# =============================================================================

if ("R2_mean" %in% colnames(master_table)) {
  best_flights <- do.call(rbind, lapply(
    split(master_table,
          list(master_table$dataset, master_table$target),
          drop = TRUE),
    function(sub) {
      best_idx <- which.max(sub$R2_mean)
      if (length(best_idx) == 0L) return(NULL)
      sub[best_idx, , drop = FALSE]
    }
  ))
  rownames(best_flights) <- NULL

  best_csv <- file.path(single_date_dir, "single_date_best_flights.csv")
  utils::write.csv(best_flights, file = best_csv, row.names = FALSE)
  log_msg(paste0("Saved: ", best_csv, " (", nrow(best_flights), " rows)"))

  # Print summary
  log_msg("Best flights per dataset x target:")
  for (i in seq_len(nrow(best_flights))) {
    r <- best_flights[i, ]
    log_msg(paste0("  ", r$dataset, " / ", r$target,
                    ": ", r$timepoint, " (DAP=", r$dap,
                    ", ", r$model, ", R2=",
                    round(r$R2_mean, 3), ")"))
  }
}


# =============================================================================
# 6. SUMMARY
# =============================================================================

log_msg(paste0("=== Single-date models: aggregation complete ==="))
log_msg(paste0("  Total result rows: ", nrow(master_table)))
log_msg(paste0("  Output dir: ", single_date_dir))


###############################################################################
# END OF 02b_aggregate_results.R
###############################################################################
