#!/bin/bash
#SBATCH --account=creskolab
#SBATCH --partition=compute
#SBATCH --job-name=scvelo
#SBATCH --output=../logs/%x_%j.out
#SBATCH --error=../logs/%x_%j.err
#SBATCH --time=06:00:00
#SBATCH --nodes=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=64G
# -----------------------------------------------------------------------------
# Step 12 (workshop Module 15) — scVelo RNA velocity.
# Needs: ${DATA}/10_for_velocity.h5ad (from 10) and the per-sample
# velocyto looms (from 11). Submit FROM scripts/ after both.
# -----------------------------------------------------------------------------
set -euo pipefail
source "${SLURM_SUBMIT_DIR}/../config/config.sh"

module purge
module load "${CONDA_MODULE}"
eval "$(conda shell.bash hook)" 2>/dev/null || true
conda activate "${PY_ENV}"

cd "${SLURM_SUBMIT_DIR}"
python 12_velocity.py

echo "==== velocity complete: see ${OUT}/12_velocity/ ===="
