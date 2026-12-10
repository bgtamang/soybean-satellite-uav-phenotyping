#!/bin/bash
###############################################################################
#
#   06_script_generator.sh
#   Whole-season models: SLURM script generator.
#
#   Same as the growth-stage mean models except for the feature aggregation:
#     per-platform : prepare_temporal_aggregation(..., growth_stage = NULL)
#     combined     : prepare_combined_temporal_aggregation(...)
#   Output goes to outputs/whole_season/ (the results of the growth-stage mean
#   models stay untouched).
#
#   12 tasks = 2 locations x 3 platforms (UAV, SATELLITE, COMBINED) x 2 targets.
#   50 repetitions (CONFIG$splitting$n_reps).
#
#   Usage:
#     cd /path/to/project
#     bash 06_whole_season/slurm/06_script_generator.sh
#     sbatch --array=1-12 06_whole_season/slurm/06_submit.sh
#
###############################################################################
set -euo pipefail

PROJECT_ROOT="/path/to/project"
echo "=== Whole-season models: SLURM script generator ==="
echo "  Project root: ${PROJECT_ROOT}"

LOCATIONS=("SF" "EF")
PLATFORMS=("UAV" "SATELLITE")
TARGETS=("yield" "peak_lai")

GEN_DIR="${PROJECT_ROOT}/06_whole_season/slurm/generated"
mkdir -p "${GEN_DIR}"
echo "  Generated scripts directory: ${GEN_DIR}"

# Common preamble emitted into every task script (sources + output dir)
read -r -d '' PREAMBLE_TEMPLATE <<'PREOF' || true
PROJECT_ROOT <- "__PROJECT_ROOT__"
source(file.path(PROJECT_ROOT, "config", "packages.R"))
source(file.path(PROJECT_ROOT, "config", "config.R"))
if (nchar(Sys.getenv("SLURM_JOB_ID", unset = "")) > 0L) {
  source(file.path(PROJECT_ROOT, "config", "config_hpc.R"))
}
source(file.path(PROJECT_ROOT, "R", "utils_common.R"))
source_utilities(PROJECT_ROOT)
# Shared functions of steps 02 and 03 (prepare_temporal_aggregation)
source(file.path(PROJECT_ROOT, "02_single_date_models",
                 "02_shared_functions.R"))
# Stacking pipeline of the growth-stage mean models
source(file.path(PROJECT_ROOT, "05_growth_stage_means",
                 "05_shared_functions.R"))
# Combined (UAV + SATELLITE) aggregator of the whole-season models
source(file.path(PROJECT_ROOT, "06_whole_season",
                 "06_whole_season_functions.R"))
load_packages(verbose = FALSE, exclude_groups = "spatial")

output_dir <- file.path(PROJECT_ROOT, "outputs", "whole_season")
ensure_dir(output_dir)
ensure_dir(file.path(output_dir, "checkpoints"))
PREOF

TASK_ID=0

# ---- Per-platform tasks (UAV, SATELLITE) ------------------------------------
for LOC in "${LOCATIONS[@]}"; do
  for PLAT in "${PLATFORMS[@]}"; do
    for TG in "${TARGETS[@]}"; do
      TASK_ID=$((TASK_ID + 1))
      SCRIPT_FILE="${GEN_DIR}/whole_season_task_${TASK_ID}.R"
      {
        echo "#!/usr/bin/env Rscript"
        echo "# Whole-season models, task ${TASK_ID}: ${LOC} | ${PLAT} | ${TG}"
        echo "${PREAMBLE_TEMPLATE}" | sed "s|__PROJECT_ROOT__|${PROJECT_ROOT}|g"
        cat <<REOF

location   <- "${LOC}"
platform   <- "${PLAT}"
target_var <- "${TG}"
ds_name    <- paste0(location, "_", platform)
log_msg(paste0("=== Whole-season models, task ${TASK_ID}: ", ds_name, " | ", target_var, " ==="))

data_file <- file.path(CONFIG\$paths\$data_processed,
                       paste0(location, "_", platform, "_harmonized.csv"))
data <- load_dataset(data_file, name = ds_name)
na_target <- is.na(data[[target_var]])
if (any(na_target)) data <- data[!na_target, , drop = FALSE]
if (nrow(data) < 20L) stop("Insufficient data: only ", nrow(data), " rows.")

# WHOLE-SEASON temporal aggregation (all timepoints)
data <- prepare_temporal_aggregation(data, target_var, CONFIG, growth_stage = NULL)
if (nrow(data) < 20L) stop("Insufficient plots after aggregation: ", nrow(data))
log_msg(paste0("Aggregated (whole-season): ", nrow(data), " plots x ", ncol(data), " columns."))

log_file <- file.path(CONFIG\$paths\$outputs_logs,
                      paste0("whole_season_", ds_name, "_", target_var, ".log"))
results <- run_meta_modeling_pipeline(
  data = data, dataset_name = ds_name, target_var = target_var,
  config = CONFIG, log_file = log_file, platform = platform,
  checkpoint_dir = file.path(output_dir, "checkpoints"))
save_results(results, output_dir, ds_name, target_var)
log_msg("=== Whole-season models, task ${TASK_ID} COMPLETE ===")
REOF
      } > "${SCRIPT_FILE}"
      echo "  Generated: whole_season_task_${TASK_ID}.R (${LOC} | ${PLAT} | ${TG})"
    done
  done
done

# ---- Combined tasks (UAV + SATELLITE fusion) --------------------------------
for LOC in "${LOCATIONS[@]}"; do
  for TG in "${TARGETS[@]}"; do
    TASK_ID=$((TASK_ID + 1))
    SCRIPT_FILE="${GEN_DIR}/whole_season_task_${TASK_ID}.R"
    {
      echo "#!/usr/bin/env Rscript"
      echo "# Whole-season models, COMBINED task ${TASK_ID}: ${LOC} | COMBINED | ${TG}"
      echo "${PREAMBLE_TEMPLATE}" | sed "s|__PROJECT_ROOT__|${PROJECT_ROOT}|g"
      cat <<REOF

location   <- "${LOC}"
platform   <- "COMBINED"
target_var <- "${TG}"
ds_name    <- paste0(location, "_COMBINED")
log_msg(paste0("=== Whole-season models, task ${TASK_ID}: ", ds_name, " | ", target_var, " ==="))

# WHOLE-SEASON combined (UAV + SATELLITE temporal, early fusion)
data <- prepare_combined_temporal_aggregation(location, target_var, CONFIG)
if (nrow(data) < 20L) stop("Insufficient plots after combined aggregation: ", nrow(data))
log_msg(paste0("Combined (whole-season): ", nrow(data), " plots x ", ncol(data), " columns."))

log_file <- file.path(CONFIG\$paths\$outputs_logs,
                      paste0("whole_season_", ds_name, "_", target_var, ".log"))
results <- run_meta_modeling_pipeline(
  data = data, dataset_name = ds_name, target_var = target_var,
  config = CONFIG, log_file = log_file, platform = platform,
  checkpoint_dir = file.path(output_dir, "checkpoints"))
save_results(results, output_dir, ds_name, target_var)
log_msg("=== Whole-season models, task ${TASK_ID} COMPLETE ===")
REOF
    } > "${SCRIPT_FILE}"
    echo "  Generated: whole_season_task_${TASK_ID}.R (${LOC} | COMBINED | ${TG})"
  done
done

echo ""
echo "  Total tasks generated: ${TASK_ID} (8 per-platform + 4 combined)"
echo "  Submit with: sbatch --array=1-${TASK_ID} 06_whole_season/slurm/06_submit.sh"
echo "=== Script generation complete ==="
