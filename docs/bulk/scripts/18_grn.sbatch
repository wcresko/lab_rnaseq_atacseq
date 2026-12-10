#!/bin/bash
#SBATCH --account=nereus
# (fallback account; submit scripts pass --account=${PIRG} from config.sh, which overrides it)
#SBATCH --partition=compute
#SBATCH --job-name=grn
#SBATCH --output=../logs/%x_%j.out
#SBATCH --error=../logs/%x_%j.err
#SBATCH --time=12:00:00
#SBATCH --nodes=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=128G
# -----------------------------------------------------------------------------
# Step 18 (optional) - gene regulatory networks: GRN_METHOD = scenic | pando
#
# In plain words:
#   Which transcription factors drive which genes in which cell types? SCENIC
#   (pySCENIC) infers regulons from expression alone plus motif rankings for a
#   model species; Pando uses a 10x Multiome object (J02) to pair peaks with
#   genes and motifs with TFs. The output is a regulon-by-cell-type activity
#   table, the starting point of the lab's CNC GRN work (Healey et al. 2026).
#
# scenic: GRN_ENV (envs/environment_grn.yml), GRN_TF_LIST, GRN_RANKING_DB,
#         GRN_MOTIF_ANNOT (cisTarget resources for KEGG_VIA-like model species;
#         genes must be renamed to that species' symbols: tools/rename_matrix.R)
# pando:  R_ENV + Pando (GitHub), GRN_OBJECT (default ${ATAC_DATA}/J02_multiome.rds)
# Checkpoint: ${OUT}/18_grn/regulon_activity_by_celltype.tsv
# -----------------------------------------------------------------------------
set -euo pipefail
source "${SLURM_SUBMIT_DIR}/../config/config.sh"
[ "${GRN_METHOD:-none}" != "none" ] || { echo "GRN_METHOD=none in config.sh - nothing to do"; exit 0; }
module purge; module load "${CONDA_MODULE}"
eval "$(conda shell.bash hook)" 2>/dev/null || true
cd "${SLURM_SUBMIT_DIR}"
if [ -s "${OUT}/18_grn/regulon_activity_by_celltype.tsv" ]; then echo "==== SKIP 18 (checkpoint exists) ===="; exit 0; fi
case "${GRN_METHOD}" in
  scenic) conda activate "${GRN_ENV}"; python 18_grn.py ;;
  pando)  conda activate "${R_ENV}"; Rscript 18_grn.R ;;
  *) echo "GRN_METHOD must be none, scenic or pando"; exit 1 ;;
esac
echo "==== 18 GRN complete: see ${OUT}/18_grn/ ===="
