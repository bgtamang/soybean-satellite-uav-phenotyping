#!/bin/bash
###############################################################################
#
#   03c_xgboost_submit.sh
#   Soybean Remote Sensing Pipeline -- Sampling-date models, XGBoost: SLURM array job
#
#   Runs the XGBoost tasks as a SLURM array job.
#   Only XGBoost is trained (one model), so each task needs fewer resources.
#
#   Prerequisites:
#     bash 03_sampling_date_models/slurm/03c_xgboost_generator.sh
#
#   Usage:
#     sbatch --array=1-<number of tasks> 03_sampling_date_models/slurm/03c_xgboost_submit.sh
#
#   Author:  Bishal G. Tamang
#
###############################################################################
#SBATCH --job-name=soybean_sampling_xgb
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --time=04:00:00
#SBATCH --partition=normal
#SBATCH --mail-type=END,FAIL
#SBATCH --mail-user=your.email@example.org

set -euo pipefail

# ---- Project root (set it here: under sbatch, BASH_SOURCE cannot locate it) --
PROJECT_ROOT="/path/to/project"
GEN_DIR="${PROJECT_ROOT}/03_sampling_date_models/slurm/generated_xgboost"

# ---- Ensure output directories exist ----------------------------------------
mkdir -p "${PROJECT_ROOT}/outputs/logs"
mkdir -p "${PROJECT_ROOT}/outputs/sampling_date/xgboost"

# ---- Run task ---------------------------------------------------------------
TASK_ID=${SLURM_ARRAY_TASK_ID}
TASK_SCRIPT="${GEN_DIR}/xgb_task_${TASK_ID}.R"

if [ ! -f "${TASK_SCRIPT}" ]; then
    echo "ERROR: Task script not found: ${TASK_SCRIPT}"
    exit 1
fi

echo "============================================================"
echo "  Sampling-date models, XGBoost -- Task ${TASK_ID}"
echo "  Script: ${TASK_SCRIPT}"
echo "  Node:   $(hostname)"
echo "  Date:   $(date)"
echo "============================================================"

cd "${PROJECT_ROOT}"

module load R   # the R module of your cluster

Rscript --vanilla "${TASK_SCRIPT}"

echo ""
echo "=== Task ${TASK_ID} finished at $(date) ==="
