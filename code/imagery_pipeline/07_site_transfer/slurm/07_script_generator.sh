#!/bin/bash
###############################################################################
#
#   07_script_generator.sh
#   Site-transfer models: SLURM script generator
#
#   Generates a task mapping file (task_map.sh) that maps SLURM array task IDs
#   to site-transfer parameter combinations.  Used by 07_submit.sh which submits
#   a single SLURM array job (one job ID for all tasks).
#
#   Task layout (84 tasks total):
#     Tasks  1-12:  Direct transfer (2 directions x 3 platforms x 2 targets)
#     Tasks 13-84:  Retraining / cross-site pooling
#                   (2 directions x 3 platforms x 2 targets x 6 proportions)
#
#   Usage:
#     cd /path/to/project
#     bash 07_site_transfer/slurm/07_script_generator.sh
#
#   Author:  Bishal G. Tamang
#
###############################################################################

set -euo pipefail

# ---- Project root: set it to the folder of the pipeline ---------------------
PROJECT_ROOT="/path/to/project"
SCRIPT_DIR="${PROJECT_ROOT}/07_site_transfer/slurm"
SITE_TRANSFER_DIR="${PROJECT_ROOT}/07_site_transfer"

GEN_DIR="${SCRIPT_DIR}/generated"
mkdir -p "${GEN_DIR}"

# ---- Experiment parameters ---------------------------------------------------
DIRECTIONS=("SF_to_EF" "EF_to_SF")
PLATFORMS=("UAV" "SATELLITE" "COMBINED")
TARGETS=("yield" "peak_lai")
PROPORTIONS=("0.1" "0.2" "0.3" "0.4" "0.5" "0.75")
LOCATIONS=("SF" "EF")

echo "=== Site-transfer models: SLURM script generator ==="
echo "  Project root: ${PROJECT_ROOT}"
echo "  Output dir:   ${GEN_DIR}"

# ---- Generate task mapping ---------------------------------------------------
MAP_FILE="${GEN_DIR}/task_map.sh"

cat > "${MAP_FILE}" << HEADER
#!/bin/bash
###############################################################################
# Auto-generated task mapping for site-transfer SLURM array job.
# Maps SLURM_ARRAY_TASK_ID -> environment variables + R script path.
#
# DO NOT EDIT -- regenerate with 07_script_generator.sh
###############################################################################

SITE_TRANSFER_DIR="${PROJECT_ROOT}/07_site_transfer"
TASK_ID="\${SLURM_ARRAY_TASK_ID}"

case "\${TASK_ID}" in
HEADER

TASK_ID=0

# ---- 1. Direct Transfer (tasks 1-12) ----------------------------------------
echo ""
echo "--- Direct transfer (tasks 1-12) ---"

for direction in "${DIRECTIONS[@]}"; do
  for platform in "${PLATFORMS[@]}"; do
    for target in "${TARGETS[@]}"; do
      TASK_ID=$((TASK_ID + 1))
      echo "  Task ${TASK_ID}: DT  ${direction} | ${platform} | ${target}"
      cat >> "${MAP_FILE}" << EOF
  ${TASK_ID})
    export TRANSFER_DIRECTION="${direction}"
    export TRANSFER_PLATFORM="${platform}"
    export TRANSFER_TARGET="${target}"
    R_SCRIPT="${SITE_TRANSFER_DIR}/07a_site_transfer.R"
    TASK_LABEL="DT_${direction}_${platform}_${target}"
    ;;
EOF
    done
  done
done

# ---- 2. Retraining / Cross-Site Pooling (tasks 13-84) -----------------------
echo ""
echo "--- Retraining (tasks 13-84) ---"

for direction in "${DIRECTIONS[@]}"; do
  for platform in "${PLATFORMS[@]}"; do
    for target in "${TARGETS[@]}"; do
      for proportion in "${PROPORTIONS[@]}"; do
        TASK_ID=$((TASK_ID + 1))
        echo "  Task ${TASK_ID}: RT  ${direction} | ${platform} | ${target} | p=${proportion}"
        cat >> "${MAP_FILE}" << EOF
  ${TASK_ID})
    export TRANSFER_DIRECTION="${direction}"
    export TRANSFER_PLATFORM="${platform}"
    export TRANSFER_TARGET="${target}"
    export TRANSFER_PROPORTION="${proportion}"
    R_SCRIPT="${SITE_TRANSFER_DIR}/07a_site_transfer.R"
    TASK_LABEL="RT_${direction}_${platform}_${target}_p${proportion}"
    ;;
EOF
      done
    done
  done
done

# ---- Close the case statement ------------------------------------------------
cat >> "${MAP_FILE}" << 'FOOTER'
  *)
    echo "ERROR: Unknown SLURM_ARRAY_TASK_ID: ${TASK_ID}"
    exit 1
    ;;
esac
FOOTER

chmod +x "${MAP_FILE}"

# ---- Summary ----------------------------------------------------------------
echo ""
echo "============================================================"
echo "  Generated task mapping: ${MAP_FILE}"
echo "  Total tasks: ${TASK_ID}"
echo ""
echo "  Submit with:"
echo "    sbatch 07_site_transfer/slurm/07_submit.sh"
echo "============================================================"
