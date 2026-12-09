#!/bin/bash
#SBATCH --account=nereus
# (fallback account; submit scripts pass --account=${PIRG} from config.sh, which overrides it)
#SBATCH --partition=compute
#SBATCH --job-name=liana
#SBATCH --output=../logs/%x_%j.out
#SBATCH --error=../logs/%x_%j.err
#SBATCH --time=04:00:00
#SBATCH --nodes=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=64G
# -----------------------------------------------------------------------------
# Step 15 (optional, LIANA=1) - ligand-receptor cell-cell communication.
# Needs ${DATA}/10_for_velocity.h5ad (from 10) and ORTHOLOG_TABLE with a
# 'human' column. Submit FROM scripts/ after run_R_steps:
#   sbatch 15_cell_communication.sbatch
# -----------------------------------------------------------------------------
#
# In plain words:
#   The SLURM wrapper for the optional LIANA step; activates the Python
#   environment and runs 15_cell_communication.py.
#
set -euo pipefail
source "${SLURM_SUBMIT_DIR}/../config/config.sh"
[ "${LIANA:-0}" = "1" ] || { echo "LIANA=0 in config.sh - nothing to do"; exit 0; }
module purge; module load "${CONDA_MODULE}"
eval "$(conda shell.bash hook)" 2>/dev/null || true
cd "${SLURM_SUBMIT_DIR}"
if [ -n "${PY_CONTAINER:-}" ] && [ -s "${PY_CONTAINER}" ]; then
  apptainer exec --bind "${WORK}" --bind "${WF}" "${PY_CONTAINER}" python 15_cell_communication.py
else
  conda activate "${PY_ENV}"; python 15_cell_communication.py
fi
echo "==== LIANA complete: see ${OUT}/15_communication/ ===="
