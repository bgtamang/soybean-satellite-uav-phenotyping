#!/bin/bash
#SBATCH --job-name=single_date_aggregate
#SBATCH --output=/path/to/project/outputs/logs/single_date_aggregate_%j.out
#SBATCH --error=/path/to/project/outputs/logs/single_date_aggregate_%j.err
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=01:00:00
#SBATCH --partition=normal
#SBATCH --mail-type=END,FAIL
#SBATCH --mail-user=your.email@example.org

###############################################################################
#
#   02_aggregate.sh
#   Single-date models: aggregation of all single-flight results
#
#   Usage (after all modeling tasks complete):
#     sbatch 02_single_date_models/slurm/02_aggregate.sh
#
#   Or with dependency:
#     sbatch --dependency=afterok:<JOB_ID> \
#       02_single_date_models/slurm/02_aggregate.sh
#
#   Author:  Bishal G. Tamang
#
###############################################################################

set -euo pipefail

PROJECT_ROOT="/path/to/project"
cd "${PROJECT_ROOT}"

module load R   # the R module of your cluster

echo "=== Single-date models: aggregation ==="
echo "Date: $(date)"

Rscript --vanilla "${PROJECT_ROOT}/02_single_date_models/02b_aggregate_results.R"

echo "=== Aggregation complete ==="
echo "Date: $(date)"

echo ""
echo "Expected outputs:"
echo "  outputs/single_date/single_date_temporal_curve.csv"
echo "  outputs/single_date/single_date_best_flights.csv"
