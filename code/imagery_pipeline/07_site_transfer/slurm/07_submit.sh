#!/bin/bash
###############################################################################
#
#   07_submit.sh
#   Site-transfer models: SLURM array job
#
#   BATCH MODE: Retraining / Cross-Site Pooling (tasks 13-84)
#   ----------------------------------------------------------
#   72 tasks, 24 at a time, 18 CPUs each.
#   50 reps × 4 models × 2 experiments (pooling + target-only) per task.
#
#   Task layout (84 total tasks):
#     Tasks  1-12:  Direct transfer (run as a separate batch with --array=1-12)
#     Tasks 13-84:  Retraining (2 dir x 3 plat x 2 tgt x 6 proportions)
#
#
#   Prerequisites:
#     bash 07_site_transfer/slurm/07_script_generator.sh
#
#   Usage:
#     sbatch 07_site_transfer/slurm/07_submit.sh
#
#   Cancel all tasks:
#     scancel <JOB_ID>
#
#   Author:  Bishal G. Tamang
#
###############################################################################

#SBATCH --job-name=soybean_transfer_retrain
#SBATCH --output=/path/to/project/outputs/logs/site_transfer_task_%a_%j.out
#SBATCH --error=/path/to/project/outputs/logs/site_transfer_task_%a_%j.err
#SBATCH --array=13-84%24
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=18
#SBATCH --mem=32G
#SBATCH --time=02:00:00
#SBATCH --partition=normal
#SBATCH --mail-type=END,FAIL
#SBATCH --mail-user=your.email@example.org

# ---- Environment setup -------------------------------------------------------
set -euo pipefail

echo "============================================================"
echo "  Site-transfer models: SLURM array task ${SLURM_ARRAY_TASK_ID}"
echo "  Job ID: ${SLURM_JOB_ID}"
echo "  Node: $(hostname)"
echo "  Date: $(date)"
echo "  CPUs: ${SLURM_CPUS_PER_TASK}"
echo "  Memory: ${SLURM_MEM_PER_NODE}MB"
echo "============================================================"

# ---- Resolve project root ----------------------------------------------------
PROJECT_ROOT="/path/to/project"
SCRIPT_DIR="${PROJECT_ROOT}/07_site_transfer/slurm"

echo "  Project root: ${PROJECT_ROOT}"
cd "${PROJECT_ROOT}"

# ---- Ensure output directories exist -----------------------------------------
mkdir -p outputs/logs
mkdir -p outputs/site_transfer

# ---- Load R module -----------------------------------------------------------
module load R   # the R module of your cluster

echo "  R version: $(R --version | head -1)"

# ---- Source task mapping (sets R_SCRIPT, TASK_LABEL, TRANSFER_* env vars) ----------
TASK_MAP="${SCRIPT_DIR}/generated/task_map.sh"

if [ ! -f "${TASK_MAP}" ]; then
  echo "ERROR: Task mapping not found: ${TASK_MAP}"
  echo "Run 07_script_generator.sh first."
  exit 1
fi

source "${TASK_MAP}"

echo "  Task label: ${TASK_LABEL}"
echo "  R script:   ${R_SCRIPT}"
echo "============================================================"

# ---- Run the R script --------------------------------------------------------
Rscript --vanilla "${R_SCRIPT}"

EXIT_CODE=$?

echo "============================================================"
echo "  Task ${SLURM_ARRAY_TASK_ID} (${TASK_LABEL}) finished with exit code: ${EXIT_CODE}"
echo "  Date: $(date)"
echo "============================================================"

exit ${EXIT_CODE}
