#!/bin/bash
#SBATCH --account=nereus
# (fallback account; submit scripts pass --account=${PIRG} from config.sh, which overrides it)
#SBATCH --partition=compute
#SBATCH --job-name=cra_count
#SBATCH --output=../logs/%x_%A_%a.out
#SBATCH --error=../logs/%x_%A_%a.err
#SBATCH --time=24:00:00
#SBATCH --nodes=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=96G
#SBATCH --array=1-4
# -----------------------------------------------------------------------------
# Step A02 (scATAC track; workshop Module 13) — cellranger-atac count, ONE
# ARRAY TASK PER SAMPLE in config/samples_atac.tsv. Writes
# ${COUNTS_ATAC}/<sample_id>/outs/ (fragments.tsv.gz + .tbi, peaks.bed,
# filtered_peak_bc_matrix.h5, web_summary.html, summary.csv).
# Submit FROM scripts/ (submit_atac.sh sets --array for you):
#   sbatch --array=1-$(($(wc -l < ../config/samples_atac.tsv)-1)) A02_cellranger_atac_count.sbatch
# -----------------------------------------------------------------------------
#
# In plain words:
#   Turns ATAC sequencing reads into, for each sample, a list of DNA fragments
#   with the cell they came from (the fragments file), a first set of peaks, and
#   the per-cell quality numbers. Every ATAC R step reads these files.
#
set -euo pipefail
source "${SLURM_SUBMIT_DIR}/../config/config.sh"

line=$(sed -n "$((SLURM_ARRAY_TASK_ID + 1))p" "${ATAC_SAMPLES_TSV}" | tr -d '\r')
sample_id=$(echo "${line}"    | cut -f1)
fastq_sample=$(echo "${line}" | cut -f2)
[ -n "${sample_id}" ] || { echo "No row ${SLURM_ARRAY_TASK_ID} in ${ATAC_SAMPLES_TSV}"; exit 1; }

# Checkpoint: skip finished samples. Delete ${COUNTS_ATAC}/<sample_id>/ to redo.
if [ -s "${COUNTS_ATAC}/${sample_id}/outs/summary.csv" ]; then
  echo "==== SKIP ${sample_id} (checkpoint exists: ${COUNTS_ATAC}/${sample_id}/outs/summary.csv) ===="
  exit 0
fi

echo "==== cellranger-atac count: ${sample_id} (FASTQ prefix: ${fastq_sample}) ===="
cd "${COUNTS_ATAC}"
"${CELLRANGER_ATAC}" count \
  --id="${sample_id}" \
  --reference="${CR_ATAC_REF}" \
  --fastqs="${ATAC_FASTQ_DIR}" \
  --sample="${fastq_sample}" \
  --localcores="${SLURM_CPUS_PER_TASK}" \
  --localmem=88

echo "==== done: ${COUNTS_ATAC}/${sample_id}/outs/ ===="
