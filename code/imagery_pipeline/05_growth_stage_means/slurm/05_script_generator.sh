#!/bin/bash
###############################################################################
#
#   05_script_generator.sh
#   Soybean Remote Sensing Pipeline -- Growth-stage mean models: SLURM script generator
#
#   Generates the R scripts of the 12 tasks of the growth-stage mean models:
#     Tasks 1-8:   Per-platform baselines
#                  2 locations x 2 platforms (UAV, SATELLITE) x 2 targets
#     Tasks 9-12:  Cross-platform combination (UAV + SATELLITE merged)
#                  2 locations x 2 targets
#
#   Per-platform tasks load single-platform harmonized data, aggregate
#   features by growth stage (mean only), then run OOF stacking.
#   Combined tasks load BOTH platforms, aggregate each separately,
#   merge by Plot_ID (early fusion), then run OOF stacking.
#
#   Usage:
#     cd /path/to/project
#     bash 05_growth_stage_means/slurm/05_script_generator.sh
#
#   Author:  Bishal G. Tamang
#
###############################################################################

set -euo pipefail

# ---- Project root: set it to the folder of the pipeline ---------------------
PROJECT_ROOT="/path/to/project"

echo "=== Growth-stage mean models: SLURM script generator ==="
echo "  Project root: ${PROJECT_ROOT}"

# ---- Define parameter grids --------------------------------------------------
LOCATIONS=("SF" "EF")
PLATFORMS=("UAV" "SATELLITE")
TARGETS=("yield" "peak_lai")

# ---- Output directory for generated scripts ----------------------------------
GEN_DIR="${PROJECT_ROOT}/05_growth_stage_means/slurm/generated"
mkdir -p "${GEN_DIR}"

echo "  Generated scripts directory: ${GEN_DIR}"

# ---- Generate per-platform task scripts (tasks 1-8) --------------------------
TASK_ID=0

for LOC in "${LOCATIONS[@]}"; do
  for PLAT in "${PLATFORMS[@]}"; do
    for TG in "${TARGETS[@]}"; do
      TASK_ID=$((TASK_ID + 1))
      SCRIPT_FILE="${GEN_DIR}/growth_stage_means_task_${TASK_ID}.R"

      cat > "${SCRIPT_FILE}" << REOF
#!/usr/bin/env Rscript
###############################################################################
# Auto-generated task script: growth-stage mean models, one platform
# Task ID:  ${TASK_ID}
# Location: ${LOC}
# Platform: ${PLAT}
# Target:   ${TG}
# Generated: $(date +%Y-%m-%d\ %H:%M:%S)
###############################################################################

PROJECT_ROOT <- "${PROJECT_ROOT}"

source(file.path(PROJECT_ROOT, "config", "packages.R"))
source(file.path(PROJECT_ROOT, "config", "config.R"))

if (nchar(Sys.getenv("SLURM_JOB_ID", unset = "")) > 0L) {
  source(file.path(PROJECT_ROOT, "config", "config_hpc.R"))
}

source(file.path(PROJECT_ROOT, "R", "utils_common.R"))
source_utilities(PROJECT_ROOT)
source(file.path(PROJECT_ROOT, "05_growth_stage_means",
                 "05_shared_functions.R"))
load_packages(verbose = FALSE, exclude_groups = "spatial")

# ---- Task parameters ----
location    <- "${LOC}"
platform    <- "${PLAT}"
target_var  <- "${TG}"
ds_name     <- paste0(location, "_", platform)

log_msg(paste0("=== Growth-stage mean Task ${TASK_ID}: ", ds_name, " | ", target_var, " ==="))

# ---- Load per-platform data (all available timepoints) ----
data_file <- file.path(CONFIG\$paths\$data_processed,
                        paste0(location, "_", platform, "_harmonized.csv"))
data <- load_dataset(data_file, name = ds_name)

# ---- Remove NA target ----
na_target <- is.na(data[[target_var]])
if (any(na_target)) {
  log_msg(paste0("Removed ", sum(na_target), " rows with NA in '", target_var, "'."))
  data <- data[!na_target, , drop = FALSE]
}

if (nrow(data) < 20L) {
  stop("Insufficient data: only ", nrow(data), " rows.")
}

# ---- Growth-stage mean aggregation ----
data <- prepare_growth_stage_mean_aggregation(data, target_var, CONFIG)

if (nrow(data) < 20L) {
  stop("Insufficient plots after aggregation: only ", nrow(data), ".")
}

log_msg(paste0("Aggregated data: ", nrow(data), " plots x ", ncol(data), " columns."))

# ---- Run OOF stacking pipeline ----
output_dir <- CONFIG\$paths\$outputs_growth_stage_means
log_file   <- file.path(CONFIG\$paths\$outputs_logs,
                        paste0("growth_stage_means_", ds_name, "_", target_var, ".log"))

cp_dir <- file.path(output_dir, "checkpoints")

results <- run_meta_modeling_pipeline(
  data           = data,
  dataset_name   = ds_name,
  target_var     = target_var,
  config         = CONFIG,
  log_file       = log_file,
  platform       = platform,
  checkpoint_dir = cp_dir
)

save_results(results, output_dir, ds_name, target_var)

log_msg(paste0("=== Growth-stage mean Task ${TASK_ID} COMPLETE ==="))
REOF

      echo "  Generated: growth_stage_means_task_${TASK_ID}.R (${LOC} | ${PLAT} | ${TG})"
    done
  done
done

# ---- Generate combined task scripts (tasks 9-12) ----------------------------

for LOC in "${LOCATIONS[@]}"; do
  for TG in "${TARGETS[@]}"; do
    TASK_ID=$((TASK_ID + 1))
    SCRIPT_FILE="${GEN_DIR}/growth_stage_means_task_${TASK_ID}.R"

    cat > "${SCRIPT_FILE}" << REOF
#!/usr/bin/env Rscript
###############################################################################
# Auto-generated task script: growth-stage mean models, COMBINED
# Task ID:  ${TASK_ID}
# Location: ${LOC}
# Platform: COMBINED (UAV + SATELLITE early fusion)
# Target:   ${TG}
# Generated: $(date +%Y-%m-%d\ %H:%M:%S)
###############################################################################

PROJECT_ROOT <- "${PROJECT_ROOT}"

source(file.path(PROJECT_ROOT, "config", "packages.R"))
source(file.path(PROJECT_ROOT, "config", "config.R"))

if (nchar(Sys.getenv("SLURM_JOB_ID", unset = "")) > 0L) {
  source(file.path(PROJECT_ROOT, "config", "config_hpc.R"))
}

source(file.path(PROJECT_ROOT, "R", "utils_common.R"))
source_utilities(PROJECT_ROOT)
source(file.path(PROJECT_ROOT, "05_growth_stage_means",
                 "05_shared_functions.R"))
load_packages(verbose = FALSE, exclude_groups = "spatial")

# ---- Task parameters ----
location    <- "${LOC}"
platform    <- "COMBINED"
target_var  <- "${TG}"
ds_name     <- paste0(location, "_COMBINED")

log_msg(paste0("=== Growth-stage mean Task ${TASK_ID}: ", ds_name, " | ", target_var, " ==="))

# ---- Load and merge UAV + SATELLITE growth-stage features ----
data <- prepare_combined_growth_stage_aggregation(
  location   = location,
  target_var = target_var,
  config     = CONFIG
)

if (nrow(data) < 20L) {
  stop("Insufficient plots after combined aggregation: only ", nrow(data), ".")
}

log_msg(paste0("Combined data: ", nrow(data), " plots x ", ncol(data), " columns."))

# ---- Run OOF stacking pipeline ----
output_dir <- CONFIG\$paths\$outputs_growth_stage_means
log_file   <- file.path(CONFIG\$paths\$outputs_logs,
                        paste0("growth_stage_means_", ds_name, "_", target_var, ".log"))

cp_dir <- file.path(output_dir, "checkpoints")

results <- run_meta_modeling_pipeline(
  data           = data,
  dataset_name   = ds_name,
  target_var     = target_var,
  config         = CONFIG,
  log_file       = log_file,
  platform       = platform,
  checkpoint_dir = cp_dir
)

save_results(results, output_dir, ds_name, target_var)

log_msg(paste0("=== Growth-stage mean Task ${TASK_ID} COMPLETE ==="))
REOF

    echo "  Generated: growth_stage_means_task_${TASK_ID}.R (${LOC} | COMBINED | ${TG})"
  done
done

N_TOTAL=${TASK_ID}

echo ""
echo "  Total tasks generated: ${N_TOTAL} (8 per-platform + 4 combined)"
echo ""
echo "  Submit with: sbatch --array=1-${N_TOTAL} 05_growth_stage_means/slurm/05_submit.sh"
echo ""
echo "=== Script generation complete ==="
