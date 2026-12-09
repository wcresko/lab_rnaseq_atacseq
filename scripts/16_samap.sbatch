#!/bin/bash
#SBATCH --account=nereus
# (fallback account; submit scripts pass --account=${PIRG} from config.sh, which overrides it)
#SBATCH --partition=compute
#SBATCH --job-name=samap
#SBATCH --output=../logs/%x_%j.out
#SBATCH --error=../logs/%x_%j.err
#SBATCH --time=12:00:00
#SBATCH --nodes=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=128G
# -----------------------------------------------------------------------------
# Step 16 (optional) - SAMap cross-species cell-type mapping between two
# finished runs. Set SAMAP_* in config.sh, run tools/samap_blast.sh first,
# then from scripts/:  sbatch 16_samap.sbatch
# Uses its own env (envs/environment_samap.yml): SAMap pins old scanpy/numba.
# -----------------------------------------------------------------------------
#
# In plain words:
#   The SLURM wrapper for the optional SAMap step; activates its own environment
#   and runs 16_samap.py.
#
set -euo pipefail
source "${SLURM_SUBMIT_DIR}/../config/config.sh"
module purge; module load "${CONDA_MODULE}"
eval "$(conda shell.bash hook)" 2>/dev/null || true
conda activate "${SAMAP_ENV:-scrnaseq-wf-samap-20261208}"
cd "${SLURM_SUBMIT_DIR}"
python 16_samap.py
echo "==== SAMap complete: see ${OUT}/16_samap/ ===="
