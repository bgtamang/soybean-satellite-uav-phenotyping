#!/bin/bash
###############################################################################
#
#   05_submit.sh
#   Soybean Remote Sensing Pipeline -- Growth-stage mean models: SLURM array job
#
#   Runs the stacking tasks of the growth-stage mean models as a SLURM array job.
#
#   Prerequisites:
#     bash 05_growth_stage_means/slurm/05_script_generator.sh
#
#   Usage:
#     sbatch --array=1-12     05_growth_stage_means/slurm/05_submit.sh  # all 12
#     sbatch --array=1        05_growth_stage_means/slurm/05_submit.sh  # one task
#     sbatch --array=1-12%6   05_growth_stage_means/slurm/05_submit.sh  # 6 concurrent
#
#   Author:  Bishal G. Tamang
#
###############################################################################
#SBATCH --job-name=soybean_means_meta
#SBATCH --output=/path/to/project/outputs/logs/growth_stage_means_%A_%a.out
#SBATCH --error=/path/to/project/outputs/logs/growth_stage_means_%A_%a.err
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=32
#SBATCH --mem=64G
#SBATCH --time=24:00:00
#SBATCH --partition=normal
#SBATCH --mail-type=END,FAIL
#SBATCH --mail-user=your.email@example.org

set -euo pipefail

# ---- Project root (set it here: under sbatch, BASH_SOURCE cannot locate it) --
PROJECT_ROOT="/path/to/project"
GEN_DIR="${PROJECT_ROOT}/05_growth_stage_means/slurm/generated"

# ---- Ensure output directories exist ----------------------------------------
mkdir -p "${PROJECT_ROOT}/outputs/logs"
mkdir -p "${PROJECT_ROOT}/outputs/growth_stage_means"

# ---- Resolve task script from array task ID ----------------------------------
TASK_ID=${SLURM_ARRAY_TASK_ID}
TASK_SCRIPT="${GEN_DIR}/growth_stage_means_task_${TASK_ID}.R"

if [ ! -f "${TASK_SCRIPT}" ]; then
    echo "ERROR: Task script not found: ${TASK_SCRIPT}"
    echo "       Run 05_script_generator.sh first."
    exit 1
fi

echo "============================================================"
echo "  Growth-stage mean models -- Task ${TASK_ID}"
echo "  Script:  ${TASK_SCRIPT}"
echo "  Node:    $(hostname)"
echo "  Date:    $(date)"
echo "============================================================"

cd "${PROJECT_ROOT}"

# ---- Run ---------------------------------------------------------------------
module load R   # the R module of your cluster

Rscript --vanilla "${TASK_SCRIPT}"

echo ""
echo "=== Task ${TASK_ID} finished at $(date) ==="
