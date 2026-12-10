#!/usr/bin/env Rscript
###############################################################################
#                                                                             #
#   04b_aggregate_results.R                                                   #
#   Soybean Remote Sensing Pipeline -- Growth-stage window models             #
#                                                                             #
#   Combines the results of all growth-stage window models into summary       #
#   tables in outputs/growth_stage_windows/:                                  #
#     growth_stage_windows_metrics_summary.csv                                #
#       dataset x growth_stage x target x model: mean, SD and CI of each      #
#       metric across the repetitions                                         #
#     growth_stage_windows_importance_summary.csv                             #
#       dataset x growth_stage x target x model: feature importance           #
#     growth_stage_windows_best_models.csv                                    #
#       best model (highest mean R2) per dataset x growth_stage x target      #
#     growth_stage_windows_all_results.rds                                    #
#       the metrics table as an R object                                      #
#                                                                             #
#   This script runs after all array jobs of the growth-stage window models   #
#   are complete (on HPC, via slurm/04_aggregate.sh; locally, as the final    #
#   step of 04_run_growth_stage_windows.R).                                   #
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

log_msg("=== Growth-stage window models: results aggregation ===")


# =============================================================================
# 2. FIND ALL RDS RESULT FILES
# =============================================================================

growth_stage_windows_dir <- CONFIG$paths$outputs_growth_stage_windows

# Search in growth_stage_windows directory and subdirectories
search_dirs <- c(
  growth_stage_windows_dir,
  file.path(growth_stage_windows_dir, "growth_stage")
)
search_dirs <- search_dirs[dir.exists(search_dirs)]

rds_files <- unlist(lapply(search_dirs, function(d) {
  list.files(d, pattern = "_results\\.rds$", full.names = TRUE,
             recursive = FALSE)
}))
rds_files <- unique(rds_files)

# Exclude checkpoint files
rds_files <- rds_files[!grepl("checkpoint", rds_files, ignore.case = TRUE)]

if (length(rds_files) == 0L) {
  stop("No growth-stage window RDS result files found in: ",
       paste(search_dirs, collapse = ", "), call. = FALSE)
}

log_msg(paste0("Found ", length(rds_files), " growth-stage window result files."))


# =============================================================================
# 3. LOAD AND COMBINE METRICS FROM ALL RESULTS
# =============================================================================

master_rows     <- list()
importance_rows <- list()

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
  growth_stage <- results$growth_stage %||% "unknown"

  # Parse base dataset from dataset_name (e.g., "SF_UAV_Vegetative" -> "SF_UAV")
  # dataset_name is constructed as DATASET_GROWTH_STAGE
  parts <- strsplit(dataset_name, "_")[[1L]]
  if (length(parts) >= 3L) {
    dataset_base <- paste(parts[1:2], collapse = "_")
  } else {
    dataset_base <- dataset_name
  }

  # --- Extract metrics per model ----------------------------------------------
  for (model_name in names(results$model_results)) {
    mr <- results$model_results[[model_name]]
    if (is.null(mr)) next

    # mr is a data.frame from aggregate_metrics_across_reps()
    # with columns: metric, mean, sd, ci_lower, ci_upper, n_reps

    # Pivot from long to wide format
    wide_row <- data.frame(
      dataset       = dataset_base,
      growth_stage  = growth_stage,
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

    # The *_mean columns are means across the repetitions; add the number of
    # repetitions, the run time and the source file.
    wide_row$n_reps          <- mr$n_reps[1L]
    wide_row$total_time_sec  <- results$total_time_seconds %||% NA_real_
    wide_row$source_file     <- basename(rds_path)

    master_rows <- c(master_rows, list(wide_row))
  }

  # --- Extract importance per model -------------------------------------------
  if (!is.null(results$importance_summary)) {
    for (model_name in names(results$importance_summary)) {
      imp <- results$importance_summary[[model_name]]
      if (is.null(imp) || nrow(imp) == 0L) next

      # Add metadata columns
      imp$dataset      <- dataset_base
      imp$growth_stage <- growth_stage
      imp$target       <- target_var
      imp$model        <- model_name

      importance_rows <- c(importance_rows, list(imp))
    }
  }
}

if (length(master_rows) == 0L) {
  stop("No valid model results extracted from any RDS files.", call. = FALSE)
}


# =============================================================================
# 4. BUILD AND SAVE METRICS SUMMARY TABLE
# =============================================================================

# Combine all rows, handling potentially different column sets
all_col_names <- unique(unlist(lapply(master_rows, colnames)))
master_table <- do.call(rbind, lapply(master_rows, function(row) {
  missing_cols <- setdiff(all_col_names, colnames(row))
  for (mc in missing_cols) row[[mc]] <- NA
  row[, all_col_names, drop = FALSE]
}))
rownames(master_table) <- NULL

# Sort by dataset, growth_stage, target, model
master_table <- master_table[
  order(master_table$dataset, master_table$growth_stage,
        master_table$target, master_table$model), ]

# Save metrics summary
ensure_dir(growth_stage_windows_dir)
metrics_csv <- file.path(growth_stage_windows_dir, "growth_stage_windows_metrics_summary.csv")
utils::write.csv(master_table, file = metrics_csv, row.names = FALSE)
log_msg(paste0("Saved metrics summary: ", metrics_csv,
                " (", nrow(master_table), " rows)"))

# Also save as RDS for downstream steps
master_rds <- file.path(growth_stage_windows_dir, "growth_stage_windows_all_results.rds")
saveRDS(master_table, file = master_rds)
log_msg(paste0("Saved master results RDS: ", master_rds))


# =============================================================================
# 5. BUILD AND SAVE IMPORTANCE SUMMARY TABLE
# =============================================================================

if (length(importance_rows) > 0L) {
  importance_table <- do.call(rbind, importance_rows)
  rownames(importance_table) <- NULL

  # Sort by dataset, growth_stage, target, model, descending mean importance
  importance_table <- importance_table[
    order(importance_table$dataset, importance_table$growth_stage,
          importance_table$target, importance_table$model,
          -importance_table$mean), ]

  imp_csv <- file.path(growth_stage_windows_dir, "growth_stage_windows_importance_summary.csv")
  utils::write.csv(importance_table, file = imp_csv, row.names = FALSE)
  log_msg(paste0("Saved importance summary: ", imp_csv,
                  " (", nrow(importance_table), " rows)"))
} else {
  log_msg("No importance data available for aggregation.", level = "WARN")
}


# =============================================================================
# 6. BUILD AND SAVE BEST MODELS TABLE
# =============================================================================

# For each dataset x growth_stage x target, find the model with highest
# mean R2 (1 - SS_res/SS_tot)

if ("R2_mean" %in% colnames(master_table)) {
  best_models_rows <- list()

  combos <- unique(master_table[, c("dataset", "growth_stage", "target"),
                                drop = FALSE])

  for (ci in seq_len(nrow(combos))) {
    ds <- combos$dataset[ci]
    gs <- combos$growth_stage[ci]
    tg <- combos$target[ci]

    sub <- master_table[master_table$dataset == ds &
                        master_table$growth_stage == gs &
                        master_table$target == tg &
                        !is.na(master_table$R2_mean), , drop = FALSE]

    if (nrow(sub) == 0L) next

    best_idx <- which.max(sub$R2_mean)
    best_row <- sub[best_idx, , drop = FALSE]
    best_row$rank <- 1L

    best_models_rows <- c(best_models_rows, list(best_row))
  }

  if (length(best_models_rows) > 0L) {
    best_models_table <- do.call(rbind, best_models_rows)
    rownames(best_models_table) <- NULL

    best_csv <- file.path(growth_stage_windows_dir, "growth_stage_windows_best_models.csv")
    utils::write.csv(best_models_table, file = best_csv, row.names = FALSE)
    log_msg(paste0("Saved best models table: ", best_csv,
                    " (", nrow(best_models_table), " rows)"))
  }
} else {
  log_msg("R2_mean column not found in master table. Skipping best models.",
          level = "WARN")
}


# =============================================================================
# 7. SUMMARY REPORT
# =============================================================================

log_msg("--- Growth-stage window models: aggregation summary ---")
log_msg(paste0("  Total model-dataset-stage-target entries: ",
                nrow(master_table)))
log_msg(paste0("  Datasets: ",
                paste(unique(master_table$dataset), collapse = ", ")))
log_msg(paste0("  Growth stages: ",
                paste(unique(master_table$growth_stage), collapse = ", ")))
log_msg(paste0("  Targets: ",
                paste(unique(master_table$target), collapse = ", ")))
log_msg(paste0("  Models: ",
                paste(unique(master_table$model), collapse = ", ")))

# Print best models by R2 for each target x growth_stage
if ("R2_mean" %in% colnames(master_table)) {
  for (tg in unique(master_table$target)) {
    for (gs in unique(master_table$growth_stage)) {
      sub <- master_table[master_table$target == tg &
                          master_table$growth_stage == gs &
                          !is.na(master_table$R2_mean), ]
      if (nrow(sub) == 0L) next
      best <- sub[which.max(sub$R2_mean), ]
      log_msg(paste0("  Best for ", tg, " / ", gs, ": ",
                      best$model, " | ", best$dataset,
                      " | R2=", sprintf("%.3f", best$R2_mean),
                      " [", sprintf("%.3f", best$R2_ci_lower),
                      ", ", sprintf("%.3f", best$R2_ci_upper), "]"))
    }
  }
}

log_msg("=== Growth-stage window models: results aggregation COMPLETE ===")


###############################################################################
# END OF 04b_aggregate_results.R
###############################################################################
