#!/bin/bash
#SBATCH --job-name=single_date_models
#SBATCH --output=/path/to/project/outputs/logs/single_date_%A_%a.out
#SBATCH --error=/path/to/project/outputs/logs/single_date_%A_%a.err
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=02:00:00
#SBATCH --partition=normal
#SBATCH --mail-type=END,FAIL
#SBATCH --mail-user=your.email@example.org

###############################################################################
#
#   02_submit.sh
#   Single-date models: SLURM array job (one flight date per task)
#
#   Prerequisites:
#     bash 02_single_date_models/slurm/02_script_generator.sh
#     (generates the task map with actual task count)
#
#   Then set --array below to match N_TASKS from generator output.
#
#   Usage:
#     sbatch 02_single_date_models/slurm/02_submit.sh
#
#   Author:  Bishal G. Tamang
#
###############################################################################

# ---- SET THIS after running 02_script_generator.sh ----
#SBATCH --array=1-96%96

set -euo pipefail

echo "============================================================"
echo "  Single-date models: Task ${SLURM_ARRAY_TASK_ID}"
echo "  Job ID: ${SLURM_JOB_ID}"
echo "  Node: $(hostname)"
echo "  Date: $(date)"
echo "============================================================"

PROJECT_ROOT="/path/to/project"
SCRIPT_DIR="${PROJECT_ROOT}/02_single_date_models/slurm"
cd "${PROJECT_ROOT}"

mkdir -p outputs/logs
mkdir -p outputs/single_date

# ---- Parse task map --------------------------------------------------------
TASK_MAP="${SCRIPT_DIR}/generated/task_map.txt"

if [ ! -f "${TASK_MAP}" ]; then
    echo "ERROR: Task map not found: ${TASK_MAP}"
    echo "Run 02_script_generator.sh first."
    exit 1
fi

PARAMS=$(grep "^${SLURM_ARRAY_TASK_ID} " "${TASK_MAP}")

if [ -z "${PARAMS}" ]; then
    echo "ERROR: No parameters for task ID ${SLURM_ARRAY_TASK_ID}"
    exit 1
fi

export DATASET=$(echo "${PARAMS}" | awk '{print $2}')
export TIMEPOINT=$(echo "${PARAMS}" | awk '{print $3}')
export TARGET=$(echo "${PARAMS}" | awk '{print $4}')

echo "  Dataset:   ${DATASET}"
echo "  Timepoint: ${TIMEPOINT}"
echo "  Target:    ${TARGET}"
echo "============================================================"

# ---- Load R and run --------------------------------------------------------
module load R   # the R module of your cluster

echo "  R version: $(R --version | head -1)"

Rscript --vanilla "${PROJECT_ROOT}/02_single_date_models/02a_single_date_modeling.R"

EXIT_CODE=$?

echo "============================================================"
echo "  Task ${SLURM_ARRAY_TASK_ID} (${DATASET}/${TIMEPOINT}/${TARGET}) exit: ${EXIT_CODE}"
echo "  Date: $(date)"
echo "============================================================"

exit ${EXIT_CODE}
