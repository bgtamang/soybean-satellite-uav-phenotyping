###############################################################################
#
#   06_whole_season_functions.R
#   Whole-season models: the growth-stage-mean stacking pipeline fed with
#   whole-season features.
#
#   Growth-stage mean models: the stack is fed with the mean of each feature
#             in each growth stage (prepare_growth_stage_mean_aggregation).
#   Whole-season models: the stack is fed with the whole-season summary of
#             prepare_temporal_aggregation() (growth_stage = NULL): mean,
#             max, min, SD and CV of each feature across ALL timepoints.
#
#   Everything downstream (OOF generation, base models, meta-learner,
#   metrics) is the same as in the growth-stage mean models; only the
#   feature aggregation differs.
#
#   This file defines the COMBINED (UAV + Satellite early-fusion) whole-season
#   aggregator. Per-platform tasks call prepare_temporal_aggregation directly.
#
#   Requires (sourced by the caller):
#     - 02_single_date_models/02_shared_functions.R  (prepare_temporal_aggregation)
#     - 05_growth_stage_means/05_shared_functions.R         (stacking pipeline)
#
###############################################################################

# -----------------------------------------------------------------------------
# prepare_combined_temporal_aggregation()
#   Whole-season analogue of prepare_combined_growth_stage_aggregation():
#   load UAV + SATELLITE harmonized data, temporally aggregate each across ALL
#   timepoints (growth_stage = NULL), prefix uav_/sat_, inner-join by Plot_ID.
# -----------------------------------------------------------------------------
prepare_combined_temporal_aggregation <- function(location, target_var, config) {

  # --- Load UAV data ---
  uav_file <- file.path(config$paths$data_processed,
                        paste0(location, "_UAV_harmonized.csv"))
  uav_data <- load_dataset(uav_file, name = paste0(location, "_UAV"))
  log_msg(paste0("Combined temporal aggregation: loaded UAV data (",
                 nrow(uav_data), " rows)."))

  # --- Load Satellite data ---
  sat_file <- file.path(config$paths$data_processed,
                        paste0(location, "_SATELLITE_harmonized.csv"))
  sat_data <- load_dataset(sat_file, name = paste0(location, "_SATELLITE"))
  log_msg(paste0("Combined temporal aggregation: loaded SATELLITE data (",
                 nrow(sat_data), " rows)."))

  # --- Remove NA target from each ---
  for (src_name in c("UAV", "SATELLITE")) {
    d <- if (src_name == "UAV") uav_data else sat_data
    na_mask <- is.na(d[[target_var]])
    if (any(na_mask)) {
      log_msg(paste0("  ", src_name, ": removed ", sum(na_mask),
                     " rows with NA in '", target_var, "'."))
      d <- d[!na_mask, , drop = FALSE]
    }
    if (src_name == "UAV") uav_data <- d else sat_data <- d
  }

  # --- WHOLE-SEASON temporal aggregation of each platform (all timepoints) ---
  uav_agg <- prepare_temporal_aggregation(uav_data, target_var, config,
                                          growth_stage = NULL)
  sat_agg <- prepare_temporal_aggregation(sat_data, target_var, config,
                                          growth_stage = NULL)

  # --- Identify feature columns in each ---
  meta_cols <- c("Plot_ID", "BC3_ID", "Ortho_ID", "Loc_ID", "Spacing",
                 "Leaf_type", "Location", "Line", target_var)
  meta_cols <- intersect(meta_cols, colnames(uav_agg))

  uav_feat_cols <- setdiff(colnames(uav_agg), meta_cols)
  sat_feat_cols <- setdiff(colnames(sat_agg), meta_cols)

  # --- Add platform prefix to feature columns ---
  uav_renamed <- uav_agg
  colnames(uav_renamed)[colnames(uav_renamed) %in% uav_feat_cols] <-
    paste0("uav_", uav_feat_cols)

  sat_renamed <- sat_agg
  colnames(sat_renamed)[colnames(sat_renamed) %in% sat_feat_cols] <-
    paste0("sat_", sat_feat_cols)

  sat_feat_only <- sat_renamed[, c("Plot_ID", paste0("sat_", sat_feat_cols)),
                               drop = FALSE]

  # --- Inner join by Plot_ID ---
  merged <- merge(uav_renamed, sat_feat_only, by = "Plot_ID")

  log_msg(paste0("Combined temporal aggregation complete: ",
                 nrow(merged), " plots (inner join) x ",
                 length(uav_feat_cols) + length(sat_feat_cols),
                 " features (", length(uav_feat_cols), " UAV + ",
                 length(sat_feat_cols), " SAT)."))

  if (nrow(merged) == 0L) {
    stop("prepare_combined_temporal_aggregation: inner join produced 0 plots.",
         call. = FALSE)
  }
  merged
}
