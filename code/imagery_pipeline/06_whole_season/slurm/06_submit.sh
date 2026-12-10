#!/bin/bash
###############################################################################
#
#   06_submit.sh
#   Whole-season models: SLURM array job.
#
#   Prerequisite:
#     bash 06_whole_season/slurm/06_script_generator.sh
#
#   Usage:
#     sbatch --array=1-12      06_whole_season/slurm/06_submit.sh   # all
#     sbatch --array=1-12%6    06_whole_season/slurm/06_submit.sh   # 6 concurrent
#     sbatch --array=9-12      06_whole_season/slurm/06_submit.sh   # combined only
#
###############################################################################
#SBATCH --job-name=soybean_whole_season
#SBATCH --output=/path/to/project/outputs/logs/whole_season_%A_%a.out
#SBATCH --error=/path/to/project/outputs/logs/whole_season_%A_%a.err
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=32
#SBATCH --mem=64G
#SBATCH --time=24:00:00
#SBATCH --partition=normal
#SBATCH --mail-type=END,FAIL
#SBATCH --mail-user=your.email@example.org

set -euo pipefail

PROJECT_ROOT="/path/to/project"
GEN_DIR="${PROJECT_ROOT}/06_whole_season/slurm/generated"

mkdir -p "${PROJECT_ROOT}/outputs/logs"
mkdir -p "${PROJECT_ROOT}/outputs/whole_season"

TASK_ID=${SLURM_ARRAY_TASK_ID}
TASK_SCRIPT="${GEN_DIR}/whole_season_task_${TASK_ID}.R"

if [ ! -f "${TASK_SCRIPT}" ]; then
    echo "ERROR: Task script not found: ${TASK_SCRIPT}"
    echo "       Run 06_script_generator.sh first."
    exit 1
fi

echo "============================================================"
echo "  Whole-season models -- Task ${TASK_ID}"
echo "  Script:  ${TASK_SCRIPT}"
echo "  Node:    $(hostname)"
echo "  Date:    $(date)"
echo "============================================================"

cd "${PROJECT_ROOT}"
module load R   # the R module of your cluster
Rscript --vanilla "${TASK_SCRIPT}"

echo ""
echo "=== Whole-season models, task ${TASK_ID} finished at $(date) ==="
