#!/bin/bash
#SBATCH --account=nereus
# (fallback account; submit scripts pass --account=${PIRG} from config.sh, which overrides it)
#SBATCH --partition=compute
#SBATCH --job-name=multiome_wnn
#SBATCH --output=../logs/%x_%j.out
#SBATCH --error=../logs/%x_%j.err
#SBATCH --time=12:00:00
#SBATCH --nodes=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=128G
# -----------------------------------------------------------------------------
# J02 — 10x Multiome joint RNA+ATAC analysis (WNN). Submit by hand, from
# scripts/, after cellranger-arc count has finished for every sample listed in
# config/samples_multiome.tsv and MULTIOME_DIR is set in config.sh:
#   sbatch join_multiome.sbatch
# Needs the ATAC env (Signac + Seurat). Checkpoint: ${ATAC_DATA}/J02_multiome.rds
# -----------------------------------------------------------------------------
#
# In plain words:
#   The SLURM wrapper that runs J02_multiome_wnn.R in the ATAC environment after
#   cellranger-arc has finished for every sample.
#
set -euo pipefail
source "${SLURM_SUBMIT_DIR}/../config/config.sh"
module purge; module load "${CONDA_MODULE}"
eval "$(conda shell.bash hook)" 2>/dev/null || true
conda activate "${ATAC_ENV}"
export R_LIBS_USER=""
export DATA="${ATAC_DATA}" OUT="${ATAC_OUT}"
cd "${SLURM_SUBMIT_DIR}"
if [ -e "${ATAC_DATA}/J02_multiome.rds" ]; then
  echo "==== SKIP J02 (checkpoint exists: ${ATAC_DATA}/J02_multiome.rds) ===="; exit 0
fi
if [ -n "${ATAC_CONTAINER:-}" ] && [ -s "${ATAC_CONTAINER}" ]; then
  apptainer exec --bind "${WORK}" "${ATAC_CONTAINER}" Rscript J02_multiome_wnn.R
else
  Rscript J02_multiome_wnn.R
fi
echo "==== J02 done. Rerun run_ATAC_steps A09 (rm ${ATAC_DATA}/A09_*) to link peaks to measured RNA ===="
