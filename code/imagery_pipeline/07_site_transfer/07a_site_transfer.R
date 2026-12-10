###############################################################################
#                                                                             #
#   07a_site_transfer.R                                                       #
#   Site-transfer models: transfer between the sites (SF <-> EF)              #
#                                                                             #
#   For each platform (UAV, Satellite, Combined):                             #
#     - Source=SF, Target=EF  AND  Source=EF, Target=SF                       #
#     - Find common features between source and target                        #
#     - Run direct_transfer() over 50 repetitions (different seeds of the     #
#       train/validation split)                                               #
#     - Run cross_site_pooling() at each proportion                           #
#     - Run target_only_training() at same proportions                        #
#     - Repeat pooling and target-only training n_reps times per proportion   #
#                                                                             #
#   Outputs saved to: outputs/site_transfer/                                  #
#                                                                             #
#   Author:  Bishal G. Tamang                                                 #
###############################################################################


# =============================================================================
# 0. SETUP
# =============================================================================

# Resolve project root and source dependencies
project_root <- tryCatch({
  # Try sourcing config for PROJECT_ROOT
  config_path <- file.path(dirname(sys.frame(1)$ofile %||% "."), "..",
                           "config", "config.R")
  if (file.exists(config_path)) {
    source(config_path)
    PROJECT_ROOT
  } else {
    normalizePath(file.path(getwd()), winslash = "/")
  }
}, error = function(e) {
  normalizePath(file.path(getwd()), winslash = "/")
})

# Source config and packages
source(file.path(project_root, "config", "packages.R"))
# Always re-source config.R to ensure fresh CONFIG
source(file.path(project_root, "config", "config.R"))
if (nchar(Sys.getenv("SLURM_JOB_ID", unset = "")) > 0L) {
  source(file.path(project_root, "config", "config_hpc.R"))
}

# Site-transfer models: use the models in CONFIG$transfer$model_names
# (LASSO, ridge, random forest, SVM)
if (!is.null(CONFIG$transfer$model_names)) {
  CONFIG$models$model_names <- CONFIG$transfer$model_names
  message("[site-transfer] Model override applied: ", paste(CONFIG$models$model_names, collapse = ", "))
} else {
  message("[site-transfer] WARNING: CONFIG$transfer$model_names is NULL, using default models")
}

# Source utilities (must source utils_common.R first to define source_utilities)
source(file.path(project_root, "R", "utils_common.R"))
source_utilities(project_root)

# Shared functions of the growth-stage mean models (feature aggregation)
source(file.path(project_root, "05_growth_stage_means",
                 "05_shared_functions.R"))

# Shared functions of the site-transfer models
source(file.path(project_root, "07_site_transfer",
                 "07_shared_functions.R"))

# Load packages (excluding spatial packages not needed on HPC)
load_packages(verbose = FALSE, exclude_groups = "spatial")

# Create output directory
out_dir <- CONFIG$paths$outputs_site_transfer
ensure_dir(out_dir)

# Log file for this script
log_file <- file.path(CONFIG$paths$outputs_logs,
                      paste0("07a_site_transfer_",
                             format(Sys.time(), "%Y%m%d_%H%M%S"), ".log"))
ensure_dir(dirname(log_file))

# Session info
init_session(CONFIG, log_dir = CONFIG$paths$outputs_logs)

log_msg("=== Site transfer: transfer between the sites (07a) ===", log_file = log_file)


# =============================================================================
# 1. CONFIGURATION
# =============================================================================

# Transfer directions: source -> target
directions <- list(
  list(source_loc = "SF", target_loc = "EF"),
  list(source_loc = "EF", target_loc = "SF")
)

# Platforms to evaluate (UAV, SATELLITE, COMBINED/Fusion)
platforms <- CONFIG$data$platforms

# Target proportions for cross-site data pooling and target-only control
proportions <- CONFIG$transfer$target_proportions
# Remove 0.0 (that is direct transfer) and 1.0 (that is within-domain baseline)
proportions <- proportions[proportions > 0 & proportions < 1]

# Target (response) variables
target_vars <- CONFIG$data$target_variables

# Number of repetitions for cross_site_pooling and target_only_training
# Number of repetitions of the site-transfer models (CONFIG$transfer)
n_reps <- CONFIG$transfer$n_reps_pooling %||% CONFIG$splitting$n_reps %||% 100L

# --- Parse TRANSFER_* environment variables for SLURM single-task mode ---
transfer_direction  <- Sys.getenv("TRANSFER_DIRECTION",  unset = "")
transfer_platform   <- Sys.getenv("TRANSFER_PLATFORM",   unset = "")
transfer_target     <- Sys.getenv("TRANSFER_TARGET",      unset = "")
transfer_proportion <- Sys.getenv("TRANSFER_PROPORTION",  unset = "")

slurm_single_task <- nchar(transfer_direction) > 0L
run_direct_transfer <- TRUE

if (slurm_single_task) {
  dir_parts <- strsplit(transfer_direction, "_to_")[[1]]
  if (length(dir_parts) != 2L)
    stop("Invalid TRANSFER_DIRECTION: '", transfer_direction,
         "'. Expected: SF_to_EF or EF_to_SF", call. = FALSE)
  directions  <- list(list(source_loc = dir_parts[1], target_loc = dir_parts[2]))
  platforms   <- transfer_platform
  target_vars <- transfer_target

  if (nchar(transfer_proportion) > 0L) {
    proportions <- as.numeric(transfer_proportion)
    run_direct_transfer <- FALSE
  } else {
    proportions <- numeric(0)
  }

  log_msg(paste0("SLURM single-task: ", transfer_direction, " / ", transfer_platform,
                  " / ", transfer_target,
                  if (nchar(transfer_proportion) > 0L)
                    paste0(" / proportion=", transfer_proportion)
                  else " / direct_transfer_only"),
          log_file = log_file)
}

log_msg(paste0("Proportions for retraining: ",
                paste(proportions, collapse = ", ")),
        log_file = log_file)


# =============================================================================
# 2. MAIN LOOP: direction x platform x target
# =============================================================================

for (dir_info in directions) {
  source_loc <- dir_info$source_loc
  target_loc <- dir_info$target_loc
  direction_label <- paste0(source_loc, "_to_", target_loc)

  log_msg(paste0("\n", strrep("=", 70)), log_file = log_file)
  log_msg(paste0("Direction: ", source_loc, " -> ", target_loc),
          log_file = log_file)
  log_msg(strrep("=", 70), log_file = log_file)

  for (platform in platforms) {
    platform_label <- tolower(platform)

    log_msg(paste0("\n--- Platform: ", platform, " ---"),
            log_file = log_file)

    # --- Load source and target datasets (per-platform only) ----------------
    # COMBINED platform is handled inside the target_var loop via
    # prepare_combined_growth_stage_aggregation() which loads both UAV + SAT
    # per-platform files internally.
    source_data <- NULL
    target_data <- NULL

    if (platform != "COMBINED") {
      source_dataset <- paste0(source_loc, "_", platform)
      target_dataset <- paste0(target_loc, "_", platform)

      source_file <- file.path(CONFIG$paths$data_processed,
                               paste0(source_dataset, "_harmonized.csv"))
      target_file <- file.path(CONFIG$paths$data_processed,
                               paste0(target_dataset, "_harmonized.csv"))

      source_data <- safe_tryCatch(
        load_dataset(source_file, name = source_dataset),
        context = paste0("Loading source: ", source_dataset),
        log_file = log_file
      )
      target_data <- safe_tryCatch(
        load_dataset(target_file, name = target_dataset),
        context = paste0("Loading target: ", target_dataset),
        log_file = log_file
      )

      if (is.null(source_data) || is.null(target_data)) {
        log_msg(paste0("Skipping ", direction_label, " / ", platform,
                        ": data loading failed."),
                level = "WARN", log_file = log_file)
        next
      }
    }

    for (target_var in target_vars) {

      # --- Growth-stage mean aggregation (all three stages) --------------------
      if (platform == "COMBINED") {
        # COMBINED: load both UAV + SAT, aggregate each by growth stage, merge
        source_agg <- safe_tryCatch(
          prepare_combined_growth_stage_aggregation(source_loc, target_var, CONFIG),
          context = paste0("Combined aggregation source: ", source_loc,
                            " / ", target_var),
          log_file = log_file
        )
        target_agg <- safe_tryCatch(
          prepare_combined_growth_stage_aggregation(target_loc, target_var, CONFIG),
          context = paste0("Combined aggregation target: ", target_loc,
                            " / ", target_var),
          log_file = log_file
        )

        if (is.null(source_agg) || is.null(target_agg)) {
          log_msg(paste0("Skipping ", direction_label, " / COMBINED / ",
                          target_var, ": aggregation failed."),
                  level = "WARN", log_file = log_file)
          next
        }
      } else {
        # Per-platform: check target variable exists, then aggregate
        if (!target_var %in% colnames(source_data) ||
            !target_var %in% colnames(target_data)) {
          log_msg(paste0("Skipping target '", target_var,
                          "': not found in both datasets."),
                  level = "WARN", log_file = log_file)
          next
        }

        source_agg <- prepare_growth_stage_mean_aggregation(
          source_data, target_var, CONFIG)
        target_agg <- prepare_growth_stage_mean_aggregation(
          target_data, target_var, CONFIG)
      }

      log_msg(paste0("  Aggregated source: ", nrow(source_agg), " plots, ",
                      "target: ", nrow(target_agg), " plots"),
              log_file = log_file)

      if (nrow(source_agg) < 10 || nrow(target_agg) < 10) {
        log_msg(paste0("Skipping target '", target_var,
                        "': insufficient plots after aggregation."),
                level = "WARN", log_file = log_file)
        next
      }

      # --- Find common features on aggregated data ----------------------------
      common_features <- find_common_features(source_agg, target_agg, CONFIG)

      if (length(common_features) == 0) {
        log_msg(paste0("Skipping ", direction_label, " / ", platform,
                        " / ", target_var, ": no common features."),
                level = "WARN", log_file = log_file)
        next
      }

      # Use aggregated data as the clean datasets
      source_clean <- source_agg
      target_clean <- target_agg

      run_label <- paste0(direction_label, "_", platform_label, "_", target_var)
      log_msg(paste0("\n  >>> ", run_label), log_file = log_file)

      # =====================================================================
      # 2a. DIRECT TRANSFER WITH MULTIPLE REPS
      # =====================================================================
      if (run_direct_transfer) {
        n_reps_dt <- CONFIG$transfer$n_reps_direct_transfer %||% 50L
        log_msg(paste0("  [Step 1] Direct transfer (", n_reps_dt, " reps)..."),
                log_file = log_file)

        # Detect available cores for parallel rep execution
        n_cores <- as.integer(Sys.getenv("SLURM_CPUS_PER_TASK", unset = "1"))
        n_cores <- max(1L, min(n_cores, n_reps_dt))
        if (n_cores > 1L) {
          log_msg(paste0("    Parallelizing ", n_reps_dt, " reps across ",
                          n_cores, " cores"),
                  log_file = log_file)
        }

        # Run direct transfer with different train/val seeds
        dt_all_reps <- parallel::mclapply(seq_len(n_reps_dt), function(r) {
          rep_seed <- get_rep_seed(r, CONFIG)
          safe_tryCatch(
            direct_transfer(source_clean, target_clean, common_features,
                            target_var, CONFIG, seed = rep_seed,
                            log_file = NULL),  # suppress per-rep logging
            context = paste0("direct_transfer: ", run_label, " rep=", r)
          )
        }, mc.cores = n_cores)

        # Count successful reps
        n_success <- sum(sapply(dt_all_reps, function(x) !is.null(x)))
        log_msg(paste0("    Direct transfer complete: ", n_success, "/",
                        n_reps_dt, " reps succeeded."),
                log_file = log_file)

        # Aggregate metrics across reps per model
        model_names <- CONFIG$models$model_names %||% c("ridge", "rf")
        aggregated_dt <- list()

        for (m in model_names) {
          m_metrics <- lapply(dt_all_reps, function(rep_res) {
            if (!is.null(rep_res) && !is.null(rep_res[[m]])) {
              rep_res[[m]]$test_metrics
            } else {
              NULL
            }
          })
          m_metrics <- Filter(Negate(is.null), m_metrics)

          if (length(m_metrics) >= 2) {
            agg <- safe_tryCatch(
              aggregate_metrics_across_reps(
                m_metrics,
                ci_level = CONFIG$ci$confidence_level %||% 0.95
              ),
              context = paste0("aggregate direct_transfer for ", m)
            )
            if (!is.null(agg)) {
              agg$model <- m
              aggregated_dt[[m]] <- agg
              # Log summary
              r2_row <- agg[agg$metric == "R2", , drop = FALSE]
              if (nrow(r2_row) > 0) {
                log_msg(paste0("    ", toupper(m), ": R2 = ",
                                round(r2_row$mean, 3), " [",
                                round(r2_row$ci_lower, 3), ", ",
                                round(r2_row$ci_upper, 3), "]"),
                        log_file = log_file)
              }
            }
          }
        }

        # Save direct transfer results
        dt_output <- list(
          direction       = direction_label,
          platform        = platform,
          target_var      = target_var,
          per_rep         = dt_all_reps,
          aggregated      = do.call(rbind, aggregated_dt),
          n_reps          = n_reps_dt,
          n_success       = n_success,
          common_features = common_features
        )

        save_path <- file.path(out_dir,
                               paste0("direct_transfer_", run_label, ".rds"))
        save_checkpoint(dt_output, save_path,
                        label = paste0("direct_transfer_", run_label))
      }  # end run_direct_transfer


      # =====================================================================
      # 2b. CROSS-SITE DATA POOLING + TARGET-ONLY AT EACH PROPORTION
      #     (parallelized across reps using mclapply)
      # =====================================================================
      log_msg("  [Step 2] Cross-site data pooling + target-only control...",
              log_file = log_file)

      # Detect available cores for parallel rep execution
      n_cores <- as.integer(Sys.getenv("SLURM_CPUS_PER_TASK", unset = "1"))
      n_cores <- max(1L, min(n_cores, n_reps))
      if (n_cores > 1L) {
        log_msg(paste0("  Parallelizing ", n_reps, " reps across ",
                        n_cores, " cores"),
                log_file = log_file)
      }

      for (prop in proportions) {
        log_msg(paste0("    Proportion: ", prop, " (", n_reps, " reps",
                        if (n_cores > 1L) paste0(", ", n_cores, " cores")
                        else "", ")"),
                log_file = log_file)

        # Run reps in batches of n_cores for intermediate checkpointing.
        combined_reps    <- vector("list", n_reps)
        target_only_reps <- vector("list", n_reps)
        batch_size <- n_cores
        n_batches  <- ceiling(n_reps / batch_size)

        for (batch_idx in seq_len(n_batches)) {
          batch_start <- (batch_idx - 1L) * batch_size + 1L
          batch_end   <- min(batch_idx * batch_size, n_reps)
          batch_reps  <- batch_start:batch_end

          batch_results <- parallel::mclapply(batch_reps, function(r) {
            rep_seed <- get_rep_seed(r, CONFIG)

            comb <- safe_tryCatch(
              cross_site_pooling(
                source_data  = source_clean,
                target_data  = target_clean,
                feature_cols = common_features,
                target_col   = target_var,
                proportion   = prop,
                config       = CONFIG,
                seed         = rep_seed,
                log_file     = NULL  # suppress per-rep logging in parallel
              ),
              context = paste0("cross_site_pooling: ", run_label,
                                " prop=", prop, " rep=", r)
            )

            tonly <- safe_tryCatch(
              target_only_training(
                target_data  = target_clean,
                feature_cols = common_features,
                target_col   = target_var,
                proportion   = prop,
                config       = CONFIG,
                seed         = rep_seed,
                log_file     = NULL
              ),
              context = paste0("target_only: ", run_label,
                                " prop=", prop, " rep=", r)
            )

            list(combined = comb, target_only = tonly)
          }, mc.cores = n_cores)

          # Store batch results
          for (i in seq_along(batch_reps)) {
            combined_reps[[batch_reps[i]]]    <- batch_results[[i]]$combined
            target_only_reps[[batch_reps[i]]] <- batch_results[[i]]$target_only
          }

          # Checkpoint after each batch
          cp_path <- file.path(out_dir,
                               paste0("checkpoint_", run_label,
                                      "_prop", prop, "_rep", batch_end, ".rds"))
          save_checkpoint(
            list(combined = combined_reps[seq_len(batch_end)],
                 target_only = target_only_reps[seq_len(batch_end)]),
            cp_path,
            label = paste0("retraining_checkpoint_rep", batch_end)
          )
        }

        log_msg(paste0("    Completed ", n_reps, " reps for proportion ", prop),
                log_file = log_file)

        # Save complete results for this proportion
        prop_output <- list(
          direction      = direction_label,
          platform       = platform,
          target_var     = target_var,
          proportion     = prop,
          combined       = combined_reps,
          target_only    = target_only_reps
        )

        prop_save_path <- file.path(
          out_dir,
          paste0("retraining_", run_label, "_prop", prop, ".rds")
        )
        save_checkpoint(prop_output, prop_save_path,
                        label = paste0("retraining_", run_label, "_prop", prop))
      }

      log_msg(paste0("  Completed: ", run_label), log_file = log_file)

    }  # end target_var loop
  }  # end platform loop
}  # end direction loop


log_msg("=== 07a_site_transfer.R complete ===", log_file = log_file)


###############################################################################
# END OF 07a_site_transfer.R
###############################################################################
