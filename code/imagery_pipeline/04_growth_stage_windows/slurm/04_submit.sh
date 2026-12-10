#!/bin/bash
###############################################################################
#
#   04_submit.sh
#   Soybean Remote Sensing Pipeline -- Growth-stage window models: SLURM array job
#
#   Runs the tasks of the growth-stage window models as a SLURM array job.
#
#   Prerequisites:
#     bash 04_growth_stage_windows/slurm/04_script_generator.sh
#
#   Usage:
#     sbatch --array=1-24     04_growth_stage_windows/slurm/04_submit.sh  # all
#     sbatch --array=1        04_growth_stage_windows/slurm/04_submit.sh  # one task
#     sbatch --array=1-24%10  04_growth_stage_windows/slurm/04_submit.sh  # 10 concurrent
#
#   Author:  Bishal G. Tamang
#
###############################################################################
#SBATCH --job-name=growth_stage_windows_gs
#SBATCH --output=/path/to/project/outputs/logs/growth_stage_windows_%A_%a.out
#SBATCH --error=/path/to/project/outputs/logs/growth_stage_windows_%A_%a.err
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --time=24:00:00
#SBATCH --partition=normal
#SBATCH --mail-type=END,FAIL
#SBATCH --mail-user=your.email@example.org

set -euo pipefail

# ---- Project root (set it here: under sbatch, BASH_SOURCE cannot locate it) --
PROJECT_ROOT="/path/to/project"
GEN_DIR="${PROJECT_ROOT}/04_growth_stage_windows/slurm/generated"
PARAM_FILE="${GEN_DIR}/param_grid.txt"

# ---- Ensure output directories exist ----------------------------------------
mkdir -p "${PROJECT_ROOT}/outputs/logs"
mkdir -p "${PROJECT_ROOT}/outputs/growth_stage_windows"

# ---- Parse parameters from grid file ----------------------------------------
TASK_ID=${SLURM_ARRAY_TASK_ID}

if [ ! -f "${PARAM_FILE}" ]; then
    echo "ERROR: Parameter grid not found: ${PARAM_FILE}"
    echo "       Run 04_script_generator.sh first."
    exit 1
fi

PARAMS=$(grep "^${TASK_ID} " "${PARAM_FILE}")

if [ -z "${PARAMS}" ]; then
    echo "ERROR: No parameters found for task ID ${TASK_ID}"
    exit 1
fi

DATASET=$(echo "${PARAMS}" | awk '{print $2}')
GROWTH_STAGE=$(echo "${PARAMS}" | awk '{print $3}')
TARGET=$(echo "${PARAMS}" | awk '{print $4}')

echo "============================================================"
echo "  Growth-stage window models -- Task ${TASK_ID}"
echo "  Dataset:      ${DATASET}"
echo "  Growth Stage: ${GROWTH_STAGE}"
echo "  Target:       ${TARGET}"
echo "  Node:         $(hostname)"
echo "  Date:         $(date)"
echo "============================================================"

cd "${PROJECT_ROOT}"

# ---- Export environment variables for the R script ---------------------------
export DATASET
export GROWTH_STAGE
export TARGET

# ---- Run ---------------------------------------------------------------------
module load R   # the R module of your cluster

Rscript --vanilla "${PROJECT_ROOT}/04_growth_stage_windows/04a_growth_stage_modeling.R"

echo ""
echo "=== Task ${TASK_ID} finished at $(date) ==="
