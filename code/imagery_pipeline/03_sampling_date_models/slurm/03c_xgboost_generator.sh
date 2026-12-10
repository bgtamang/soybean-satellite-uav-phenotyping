#!/bin/bash
###############################################################################
#
#   03c_xgboost_generator.sh
#   Soybean Remote Sensing Pipeline -- Sampling-date models, XGBoost: script generator
#
#   Generates the per-task R scripts of the XGBoost sampling-date models
#   (early stopping after 20 rounds, at most 500 rounds).
#
#   Usage:
#     bash 03_sampling_date_models/slurm/03c_xgboost_generator.sh
#
#   Author:  Bishal G. Tamang
#
###############################################################################

set -euo pipefail

# ---- Resolve project root ---------------------------------------------------
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
STEP_DIR="$(dirname "$SCRIPT_DIR")"
PROJECT_ROOT="$(dirname "$STEP_DIR")"

echo "=== Sampling-date models, XGBoost: script generator ==="
echo "  Project root: ${PROJECT_ROOT}"

# ---- Configuration ----------------------------------------------------------
DATASETS=("SF_UAV" "EF_UAV" "SF_SATELLITE" "EF_SATELLITE")

# Find LAI timepoints per dataset from the harmonized CSVs
DATA_DIR="${PROJECT_ROOT}/data/processed"

# ---- Output directory for generated scripts ----------------------------------
GEN_DIR="${SCRIPT_DIR}/generated_xgboost"
mkdir -p "${GEN_DIR}"

echo "  Generated scripts directory: ${GEN_DIR}"

# ---- Generate task scripts ---------------------------------------------------
TASK_ID=0

for DS in "${DATASETS[@]}"; do
  DATA_FILE="${DATA_DIR}/${DS}_harmonized.csv"

  if [ ! -f "${DATA_FILE}" ]; then
    echo "  WARNING: Data file not found: ${DATA_FILE}"
    continue
  fi

  # Extract unique LAI timepoints from the CSV header and data
  # Get column names that match LAI_TP## pattern
  HEADER=$(head -1 "${DATA_FILE}")

  # Get unique LAI_TP_Matched values from the data
  LAI_TPS=$(awk -F',' 'NR==1 {
    for (i=1; i<=NF; i++) {
      if ($i ~ /LAI_TP_Matched/) { col=i; break }
    }
    next
  }
  { print $col }' "${DATA_FILE}" | sort -u | grep -E '^"?TP[0-9]+' | sed 's/"//g' | sort)

  for TP in ${LAI_TPS}; do
    LAI_COL="LAI_${TP}"

    # Check if this LAI column exists in the header
    if echo "${HEADER}" | grep -q "${LAI_COL}"; then
      TASK_ID=$((TASK_ID + 1))
      DS_NAME="${DS}_LAI_${TP}"
      SCRIPT_FILE="${GEN_DIR}/xgb_task_${TASK_ID}.R"

      cat > "${SCRIPT_FILE}" << REOF
#!/usr/bin/env Rscript
###############################################################################
# Auto-generated task script: sampling-date models, XGBoost
# Task ID:    ${TASK_ID}
# Dataset:    ${DS}
# Target:     ${LAI_COL}
# Timepoint:  ${TP}
# Generated:  $(date +%Y-%m-%d\ %H:%M:%S)
#
# XGBoost settings: early_stop=20, nrounds_max=500
###############################################################################

PROJECT_ROOT <- "${PROJECT_ROOT}"

source(file.path(PROJECT_ROOT, "config", "packages.R"))
source(file.path(PROJECT_ROOT, "config", "config.R"))

if (nchar(Sys.getenv("SLURM_JOB_ID", unset = "")) > 0L) {
  source(file.path(PROJECT_ROOT, "config", "config_hpc.R"))
}

source(file.path(PROJECT_ROOT, "R", "utils_common.R"))
source_utilities(PROJECT_ROOT)
source(file.path(PROJECT_ROOT, "02_single_date_models",
                 "02_shared_functions.R"))
load_packages(verbose = FALSE, exclude_groups = "spatial")

# Source the XGBoost pipeline function
XGBOOST_LIB_ONLY <- TRUE
source(file.path(PROJECT_ROOT, "03_sampling_date_models",
                 "03c_xgboost_models.R"))

# ---- Task parameters ----
dataset    <- "${DS}"
target_var <- "${LAI_COL}"
timepoint  <- "${TP}"
ds_name    <- "${DS_NAME}"

task_id <- Sys.getenv("SLURM_ARRAY_TASK_ID", unset = "${TASK_ID}")

log_msg(paste0("=== XGBoost Task ${TASK_ID}: ", ds_name, " ==="))

# ---- Load data ----
data_file <- file.path(CONFIG\$paths\$data_processed,
                        paste0(dataset, "_harmonized.csv"))
data <- load_dataset(data_file, name = dataset)

# ---- Filter to timepoint ----
tp_data <- prepare_timepoint_data(data, "LAI_TP_Matched",
                                   timepoint, target_var, CONFIG)

if (tp_data\$n_plots < 10L) {
  stop("Insufficient plots: only ", tp_data\$n_plots)
}

log_msg(paste0("Data: ", tp_data\$n_plots, " plots x ",
                tp_data\$n_features, " features"))

# ---- Run XGBoost-only pipeline ----
target_info <- list(label = target_var, type = "lai_individual")
output_dir  <- file.path(CONFIG\$paths\$outputs_sampling_date, "xgboost")
log_file    <- file.path(CONFIG\$paths\$outputs_logs,
                          paste0("sampling_date_xgboost_", ds_name, ".log"))

ensure_dir(output_dir)

results <- run_xgboost_only_pipeline(
  data         = tp_data\$data,
  dataset_name = ds_name,
  target_var   = target_var,
  target_info  = target_info,
  config       = CONFIG,
  log_file     = log_file
)

save_model_results(results, output_dir, ds_name, target_info, task_id)

log_msg(paste0("=== XGBoost Task ${TASK_ID} COMPLETE ==="))
REOF

      echo "  Generated: xgb_task_${TASK_ID}.R (${DS} | ${LAI_COL})"
    fi
  done
done

N_TOTAL=${TASK_ID}
echo ""
echo "  Total tasks generated: ${N_TOTAL}"
echo ""
echo "  Submit with:"
echo "    sbatch --array=1-${N_TOTAL} 03_sampling_date_models/slurm/03c_xgboost_submit.sh"
echo ""
echo "=== Script generation complete ==="
