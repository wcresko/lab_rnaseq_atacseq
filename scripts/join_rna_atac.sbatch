#!/bin/bash
#SBATCH --account=nereus
# (fallback account; submit scripts pass --account=${PIRG} from config.sh, which overrides it)
#SBATCH --partition=compute
#SBATCH --job-name=join_rna_atac
#SBATCH --output=../logs/%x_%j.out
#SBATCH --error=../logs/%x_%j.err
#SBATCH --time=08:00:00
#SBATCH --nodes=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=96G
# -----------------------------------------------------------------------------
# Step J01 — join the two tracks: transfer cell-type labels from the annotated
# scRNA-seq object (RNA step 06) to the scATAC cells (ATAC step A06) through
# gene-activity scores. Needs both tracks finished. Runs in the ATAC env.
# Submit FROM scripts/:  sbatch join_rna_atac.sbatch
# -----------------------------------------------------------------------------
#
# In plain words:
#   The SLURM wrapper that runs J01_join_rna_atac.R in the ATAC environment,
#   once both tracks have finished.
#
set -euo pipefail
source "${SLURM_SUBMIT_DIR}/../config/config.sh"

module purge
module load "${CONDA_MODULE}"
eval "$(conda shell.bash hook)" 2>/dev/null || true
conda activate "${ATAC_ENV}"
export R_LIBS_USER=""
export DATA="${ATAC_DATA}" OUT="${ATAC_OUT}" SAMPLES_TSV="${ATAC_SAMPLES_TSV}" COUNTS="${COUNTS_ATAC}"

cd "${SLURM_SUBMIT_DIR}"
Rscript J01_join_rna_atac.R
echo "==== join complete: see ${ATAC_OUT}/J01_join/ ===="
