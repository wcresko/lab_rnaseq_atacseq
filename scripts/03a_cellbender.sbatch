#!/bin/bash
#SBATCH --account=nereus
# (fallback account; submit scripts pass --account=${PIRG} from config.sh, which overrides it)
#SBATCH --partition=gpu
#SBATCH --gres=gpu:1
#SBATCH --job-name=cellbender
#SBATCH --output=../logs/%x_%A_%a.out
#SBATCH --error=../logs/%x_%A_%a.err
#SBATCH --time=06:00:00
#SBATCH --nodes=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=32G
# -----------------------------------------------------------------------------
# 03a_cellbender.sbatch - ambient RNA removal with CellBender (AMBIENT=cellbender)
#
# In plain words:
#   Every droplet carries some free-floating RNA from broken cells. CellBender
#   learns that background from the empty droplets (a neural network, so it needs
#   a GPU) and subtracts it from each cell. SoupX (AMBIENT=soupx, inside 03) does
#   the same with a simpler model and no GPU. This job runs once per sample
#   between 02 and the R steps; 03 then reads cellbender_filtered_seurat.h5.
#
# In:  ${COUNTS}/<sample_id>/outs/raw_feature_bc_matrix.h5 (or the raw directory)
# Out: ${COUNTS}/<sample_id>/cellbender/cellbender_filtered_seurat.h5 (+ report html, pdf)
# Settings: CELLBENDER_ENV, CELLBENDER_FPR, CELLBENDER_EPOCHS, EXPECT_CELLS, PART_GPU
# Checkpoint: skipped when the output h5 exists.
# -----------------------------------------------------------------------------
set -euo pipefail
source "${SLURM_SUBMIT_DIR}/../config/config.sh"
module purge; module load "${CONDA_MODULE}"
eval "$(conda shell.bash hook)" 2>/dev/null || true
conda activate "${CELLBENDER_ENV}"

line=$(sed -n "$((SLURM_ARRAY_TASK_ID + 1))p" "${SAMPLES_TSV}" | tr -d '\r')
sample_id=$(echo "${line}" | cut -f1)
[ -n "${sample_id}" ] || { echo "No row ${SLURM_ARRAY_TASK_ID} in ${SAMPLES_TSV}"; exit 1; }
d="${COUNTS}/${sample_id}"; od="${d}/cellbender"; mkdir -p "${od}"
if [ -s "${od}/cellbender_filtered_seurat.h5" ]; then echo "==== SKIP ${sample_id} (cellbender output exists) ===="; exit 0; fi
raw="${d}/outs/raw_feature_bc_matrix.h5"; [ -s "${raw}" ] || raw="${d}/outs/raw_feature_bc_matrix"
[ -e "${raw}" ] || { echo "!! ${sample_id}: no raw matrix under ${d}/outs (02 not finished?)"; exit 1; }

echo "==== CellBender ${sample_id}: expected ${EXPECT_CELLS} cells, fpr ${CELLBENDER_FPR}, ${CELLBENDER_EPOCHS} epochs ===="
cellbender remove-background --cuda --input "${raw}" --output "${od}/cellbender.h5" \
  --expected-cells "${EXPECT_CELLS}" --total-droplets-included "$(( EXPECT_CELLS * 3 ))" \
  --fpr "${CELLBENDER_FPR}" --epochs "${CELLBENDER_EPOCHS}"

# CellBender >= 0.3 writes an h5 that Seurat's Read10X_h5 cannot open as is; ptrepack
# (PyTables, in the env) copies the matrix group into a plain 10x-style h5
ptrepack --complevel 5 "${od}/cellbender_filtered.h5:/matrix" "${od}/cellbender_filtered_seurat.h5:/matrix"
echo "==== CellBender done: ${od}/cellbender_filtered_seurat.h5 (report: ${od}/cellbender_report.html) ===="
