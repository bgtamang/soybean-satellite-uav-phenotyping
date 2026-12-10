#!/bin/bash
###############################################################################
#
#   03_aggregate.sh
#   Soybean Remote Sensing Pipeline -- Sampling-date models: aggregation (SLURM)
#
#   Runs 03b_aggregate_results.R to combine the results of all sampling-date
#   models into one table.
#
#   This should be submitted AFTER all array jobs from 03_submit.sh complete.
#
#   Usage:
#     # Option A: Submit with explicit dependency on the array job
#     JOB_ID=$(sbatch --parsable 03_sampling_date_models/slurm/03_submit.sh)
#     sbatch --dependency=afterok:${JOB_ID} 03_sampling_date_models/slurm/03_aggregate.sh
#
#     # Option B: Submit manually after confirming all array tasks finished
#     sbatch 03_sampling_date_models/slurm/03_aggregate.sh
#
#   Author:  Bishal G. Tamang
#
###############################################################################

#SBATCH -N 1
#SBATCH -n 4
#SBATCH --mem=16G
#SBATCH --time=02:00:00
#SBATCH -J sampling_date_agg
#SBATCH -o /path/to/project/outputs/logs/sampling_date_aggregate.out
#SBATCH -e /path/to/project/outputs/logs/sampling_date_aggregate.err
#SBATCH -p normal
#SBATCH --mail-type=END,FAIL
#SBATCH --mail-user=your.email@example.org

# ---------------------------------------------------------------------------
# Environment setup
# ---------------------------------------------------------------------------
echo "============================================================"
echo "  Sampling-date models: results aggregation"
echo "  Job ID: ${SLURM_JOB_ID}"
echo "  Node:   $(hostname)"
echo "  Start:  $(date)"
echo "============================================================"

module load R   # the R module of your cluster

BASE_DIR="/path/to/project"
cd "${BASE_DIR}" || { echo "ERROR: Cannot cd to ${BASE_DIR}"; exit 1; }

# Create log directory
mkdir -p "${BASE_DIR}/outputs/logs"

# Export environment for HPC detection
export SLURM_JOB_ID

# ---------------------------------------------------------------------------
# Pre-flight check: check that result files exist
# ---------------------------------------------------------------------------
echo ""
echo "Checking for sampling-date result files..."

SAMPLING_DATE_DIR="${BASE_DIR}/outputs/sampling_date"
N_RDS=$(find "${SAMPLING_DATE_DIR}" -name "*_results.rds" 2>/dev/null | wc -l)

if [[ ${N_RDS} -eq 0 ]]; then
    echo "WARNING: No sampling-date RDS result files found in ${SAMPLING_DATE_DIR}"
    echo "  This may indicate that the array jobs have not completed yet."
    echo "  Proceeding anyway -- 03b_aggregate_results.R will handle the error."
fi

echo "Found ${N_RDS} result RDS files."
echo ""

# ---------------------------------------------------------------------------
# Run aggregation script
# ---------------------------------------------------------------------------
SCRIPT="${BASE_DIR}/03_sampling_date_models/03b_aggregate_results.R"

if [[ ! -f "${SCRIPT}" ]]; then
    echo "ERROR: Aggregation script not found: ${SCRIPT}"
    exit 1
fi

echo "Executing: ${SCRIPT}"
echo ""

Rscript --vanilla "${SCRIPT}"
EXIT_CODE=$?

# ---------------------------------------------------------------------------
# Post-run summary
# ---------------------------------------------------------------------------
echo ""

if [[ ${EXIT_CODE} -eq 0 ]]; then
    echo "============================================================"
    echo "  Sampling-date models: aggregation SUCCESSFUL"
    echo ""
    echo "  Output files:"
    ls -lh "${SAMPLING_DATE_DIR}"/sampling_date_all_results.* 2>/dev/null
    echo ""
    echo "  End time: $(date)"
    echo "============================================================"
else
    echo "============================================================"
    echo "  Sampling-date models: aggregation FAILED (exit code: ${EXIT_CODE})"
    echo ""
    echo "  Check error log: outputs/logs/sampling_date_aggregate.err"
    echo "  End time: $(date)"
    echo "============================================================"
fi

exit ${EXIT_CODE}
