#!/usr/bin/env Rscript
###############################################################################
#                                                                             #
#   03b_aggregate_results.R                                                   #
#   Soybean Remote Sensing Pipeline -- Sampling-date models: aggregation      #
#                                                                             #
#   Combines all individual timepoint LAI results into a single master        #
#   table of model performance across the LAI measurement timepoints.         #
#                                                                             #
#   This script is run AFTER all array jobs complete (on HPC, via             #
#   slurm/03_aggregate.sh; locally, as the final step of                      #
#   03_run_sampling_date_models.R).                                           #
#                                                                             #
#   Outputs:                                                                  #
#     outputs/sampling_date/sampling_date_all_results.csv (metrics table)     #
#     outputs/sampling_date/sampling_date_all_results.rds (same, as RDS)      #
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

if (nchar(Sys.getenv("SLURM_JOB_ID", unset = "")) > 0L) {
  source(file.path(PROJECT_ROOT, "config", "config_hpc.R"))
}

source(file.path(PROJECT_ROOT, "R", "utils_common.R"))
source_utilities(PROJECT_ROOT)
load_packages(verbose = FALSE, exclude_groups = "spatial")

log_msg("=== Sampling-date models: results aggregation ===")


# =============================================================================
# 2. FIND ALL RDS RESULT FILES
# =============================================================================

sampling_date_dir <- CONFIG$paths$outputs_sampling_date

# Search in subdirectory and root
search_dirs <- c(
  file.path(sampling_date_dir, "individual_timepoints"),
  sampling_date_dir  # also check root in case of flat structure
)
search_dirs <- search_dirs[dir.exists(search_dirs)]

rds_files <- unlist(lapply(search_dirs, function(d) {
  list.files(d, pattern = "_results\\.rds$", full.names = TRUE,
             recursive = FALSE)
}))
rds_files <- unique(rds_files)

if (length(rds_files) == 0L) {
  stop("No sampling-date RDS result files found in: ",
       paste(search_dirs, collapse = ", "), call. = FALSE)
}

log_msg(paste0("Found ", length(rds_files), " sampling-date result files."))


# =============================================================================
# 3. LOAD AND COMBINE METRICS FROM ALL RESULTS
# =============================================================================

master_rows <- list()

for (rds_path in rds_files) {

  results <- tryCatch(
    readRDS(rds_path),
    error = function(e) {
      log_msg(paste0("Failed to read ", basename(rds_path), ": ",
                      conditionMessage(e)),
              level = "WARN")
      NULL
    }
  )

  if (is.null(results)) next

  dataset_name <- results$dataset_name %||% "unknown"
  target_var   <- results$target_var   %||% "unknown"

  # Parse dataset and timepoint from dataset_name
  # Convention: "SF_UAV_LAI_TP03"
  parts <- strsplit(dataset_name, "_")[[1L]]
  if (length(parts) >= 3L) {
    dataset_base <- paste(parts[1:2], collapse = "_")
    timepoint_or_agg <- paste(parts[3:length(parts)], collapse = "_")
  } else {
    dataset_base <- dataset_name
    timepoint_or_agg <- "unknown"
  }

  for (model_name in names(results$model_results)) {
    mr <- results$model_results[[model_name]]
    if (is.null(mr)) next

    # mr is a data.frame from aggregate_metrics_across_reps()
    # with columns: metric, mean, sd, ci_lower, ci_upper, n_reps

    # Pivot from long to wide format
    wide_row <- data.frame(
      dataset       = dataset_base,
      timepoint     = timepoint_or_agg,
      target        = target_var,
      model         = model_name,
      stringsAsFactors = FALSE
    )

    for (row_i in seq_len(nrow(mr))) {
      m_name <- mr$metric[row_i]
      wide_row[[paste0(m_name, "_mean")]]     <- mr$mean[row_i]
      wide_row[[paste0(m_name, "_sd")]]       <- mr$sd[row_i]
      wide_row[[paste0(m_name, "_ci_lower")]] <- mr$ci_lower[row_i]
      wide_row[[paste0(m_name, "_ci_upper")]] <- mr$ci_upper[row_i]
    }

    wide_row$n_reps          <- mr$n_reps[1L]
    wide_row$total_time_sec  <- results$total_time_seconds %||% NA_real_
    wide_row$source_file     <- basename(rds_path)

    master_rows <- c(master_rows, list(wide_row))
  }
}

if (length(master_rows) == 0L) {
  stop("No valid model results extracted from any RDS files.", call. = FALSE)
}

# Combine all rows, handling potentially different column sets
all_col_names <- unique(unlist(lapply(master_rows, colnames)))
master_table <- do.call(rbind, lapply(master_rows, function(row) {
  missing_cols <- setdiff(all_col_names, colnames(row))
  for (mc in missing_cols) row[[mc]] <- NA
  row[, all_col_names, drop = FALSE]
}))
rownames(master_table) <- NULL

# Sort by dataset, target, timepoint, model
master_table <- master_table[
  order(master_table$dataset, master_table$target,
        master_table$timepoint, master_table$model), ]


# =============================================================================
# 4. SAVE MASTER TABLE
# =============================================================================

ensure_dir(sampling_date_dir)
master_csv <- file.path(sampling_date_dir, "sampling_date_all_results.csv")
utils::write.csv(master_table, file = master_csv, row.names = FALSE)
log_msg(paste0("Saved master results table: ", master_csv,
                " (", nrow(master_table), " rows)"))

# Also save as RDS for downstream steps
master_rds <- file.path(sampling_date_dir, "sampling_date_all_results.rds")
saveRDS(master_table, file = master_rds)
log_msg(paste0("Saved master results RDS: ", master_rds))


# =============================================================================
# 5. SUMMARY REPORT
# =============================================================================

log_msg("--- Sampling-date models: aggregation summary ---")
log_msg(paste0("  Total models x datasets x timepoints: ",
                nrow(master_table)))
log_msg(paste0("  Datasets: ",
                paste(unique(master_table$dataset), collapse = ", ")))
log_msg(paste0("  Targets: ",
                paste(unique(master_table$target), collapse = ", ")))
log_msg(paste0("  Models: ",
                paste(unique(master_table$model), collapse = ", ")))

# Print top models by R2 for each target
for (tg in unique(master_table$target)) {
  sub <- master_table[master_table$target == tg & !is.na(master_table$R2_mean), ]
  if (nrow(sub) == 0L) next
  best <- sub[which.max(sub$R2_mean), ]
  log_msg(paste0("  Best for ", tg, ": ", best$model, " | ",
                  best$dataset, " / ", best$timepoint,
                  " | R2=", sprintf("%.3f", best$R2_mean),
                  " +/- ", sprintf("%.3f", best$R2_sd)))
}

log_msg("=== Sampling-date models: results aggregation COMPLETE ===")


###############################################################################
# END OF 03b_aggregate_results.R
###############################################################################
