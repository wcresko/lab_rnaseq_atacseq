#!/bin/bash
#SBATCH --account=nereus
# (fallback account; submit scripts pass --account=${PIRG} from config.sh, which overrides it)
#SBATCH --partition=compute
#SBATCH --job-name=velocyto
#SBATCH --output=../logs/%x_%A_%a.out
#SBATCH --error=../logs/%x_%A_%a.err
#SBATCH --time=12:00:00
#SBATCH --nodes=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=64G
#SBATCH --array=1-4
# -----------------------------------------------------------------------------
# Step 11 (workshop Module 15) — velocyto: spliced/unspliced counting from
# each sample's Cell Ranger output. Produces counts/<sample>/velocyto/*.loom,
# which the scVelo step (12) merges with the analyzed object.
# One array task per sample, same --array convention as 02.
# Submit FROM scripts/ AFTER 02 completes.
# -----------------------------------------------------------------------------
#
# In plain words:
#   Counts, for every gene in every cell, how many reads came from unspliced
#   (new) versus spliced (mature) RNA. The ratio hints at whether a gene is
#   being switched on or off, which step 12 turns into a direction for each
#   cell.
#
set -euo pipefail
source "${SLURM_SUBMIT_DIR}/../config/config.sh"

module purge
module load "${CONDA_MODULE}"
eval "$(conda shell.bash hook)" 2>/dev/null || true
conda activate "${PY_ENV}"

line=$(sed -n "$((SLURM_ARRAY_TASK_ID + 1))p" "${SAMPLES_TSV}" | tr -d '\r')
sample_id=$(echo "${line}" | cut -f1)
[ -n "${sample_id}" ] || { echo "No row ${SLURM_ARRAY_TASK_ID} in ${SAMPLES_TSV}"; exit 1; }

# Checkpoint: skip samples that already have a loom. To redo one (e.g. after
# adding REPEATS_GTF), delete ${COUNTS}/<sample_id>/velocyto/.
if compgen -G "${COUNTS}/${sample_id}/velocyto/*.loom" > /dev/null; then
  echo "==== SKIP ${sample_id} (loom exists in ${COUNTS}/${sample_id}/velocyto/) ===="
  exit 0
fi

echo "==== velocyto run10x: ${sample_id} ===="
mask_opt=()
[ -n "${REPEATS_GTF:-}" ] && [ -s "${REPEATS_GTF}" ] && mask_opt=(-m "${REPEATS_GTF}")
velocyto run10x --samtools-threads "${SLURM_CPUS_PER_TASK}" "${mask_opt[@]}" \
  "${COUNTS}/${sample_id}" \
  "${GENOME_GTF}"

echo "==== done: ${COUNTS}/${sample_id}/velocyto/ ===="

# KEEP_BAM=0: the BAM (often 20-60 GB/sample) is only needed by velocyto; once
# the loom exists, drop it. Cell Ranger can regenerate it from the FASTQs.
if [ "${KEEP_BAM:-1}" = "0" ] && compgen -G "${COUNTS}/${sample_id}/velocyto/*.loom" > /dev/null; then
  bam="${COUNTS}/${sample_id}/outs/possorted_genome_bam.bam"
  [ -f "${bam}" ] && { echo "KEEP_BAM=0: removing ${bam} ($(du -h "${bam}" | cut -f1))"; rm -f "${bam}" "${bam}.bai"; }
fi
