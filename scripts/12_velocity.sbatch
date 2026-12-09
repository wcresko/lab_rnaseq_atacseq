#!/bin/bash
#SBATCH --account=nereus
# (fallback account; submit scripts pass --account=${PIRG} from config.sh, which overrides it)
#SBATCH --partition=compute
#SBATCH --job-name=scvelo
#SBATCH --output=../logs/%x_%j.out
#SBATCH --error=../logs/%x_%j.err
#SBATCH --time=06:00:00
#SBATCH --nodes=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=64G
# -----------------------------------------------------------------------------
# Step 12 (workshop Module 15) - scVelo RNA velocity.
# Needs: ${DATA}/10_for_velocity.h5ad (from 10) and the per-sample
# velocyto looms (from 11). Submit FROM scripts/ after both.
# VELOCITY_MODE=stochastic (default, fast) | dynamical (fits full kinetics,
# gives latent time; 5-10x slower). PY_CONTAINER: run inside Apptainer.
# -----------------------------------------------------------------------------
#
# In plain words:
#   The small SLURM wrapper that activates the Python environment and runs
#   12_velocity.py after steps 10 and 11 have finished.
#
set -euo pipefail
source "${SLURM_SUBMIT_DIR}/../config/config.sh"

module purge
module load "${CONDA_MODULE}"
eval "$(conda shell.bash hook)" 2>/dev/null || true
cd "${SLURM_SUBMIT_DIR}"
if [ "${VELOCITY_MODE:-stochastic}" = "dynamical" ]; then
  echo "#### VELOCITY_MODE=dynamical: expect several hours on a full data set ####"
fi
if [ -n "${PY_CONTAINER:-}" ] && [ -s "${PY_CONTAINER}" ]; then
  apptainer exec --bind "${WORK}" --bind "${WF}" "${PY_CONTAINER}" python 12_velocity.py
else
  conda activate "${PY_ENV}"
  python 12_velocity.py
fi

echo "==== velocity complete: see ${OUT}/12_velocity/ ===="
