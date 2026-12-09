#!/bin/bash
#SBATCH --account=nereus
# (fallback account; submit scripts pass --account=${PIRG} from config.sh, which overrides it)
#SBATCH --partition=compute
#SBATCH --job-name=bulk_trim
#SBATCH --output=../logs/%x_%A_%a.out
#SBATCH --error=../logs/%x_%A_%a.err
#SBATCH --time=04:00:00
#SBATCH --nodes=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=16G
# -----------------------------------------------------------------------------
# Step B02 - read trimming and per-sample QC with fastp, one array task per sample.
#
# In plain words:
#   Bulk reads carry adapter sequence and low-quality tails that single-cell
#   tools handle internally but salmon and STAR do not. fastp trims them and
#   writes a QC report per sample (read counts, duplication, insert size,
#   adapter content). The reports are gathered into one MultiQC page by
#   run_bulk_steps.sbatch, which is the first thing to look at.
#
# In:  ${BULK_FASTQ_DIR}/<fastq_sample>_S*_R1_001.fastq.gz (+ R2 when BULK_PAIRED=1)
# Out: ${COUNTS_BULK}/<sample_id>/trimmed_R1.fastq.gz (+R2), fastp.json, fastp.html
# Checkpoint: skipped when fastp.json exists. Submit via submit_bulk.sh.
# -----------------------------------------------------------------------------
set -euo pipefail
source "${SLURM_SUBMIT_DIR}/../config/config.sh"
module purge; module load "${CONDA_MODULE}"
eval "$(conda shell.bash hook)" 2>/dev/null || true
conda activate "${BULK_ENV}"

line=$(sed -n "$((SLURM_ARRAY_TASK_ID + 1))p" "${BULK_SAMPLES_TSV}" | tr -d '\r')
sample_id=$(echo "${line}" | cut -f1); fq=$(echo "${line}" | cut -f2)
[ -n "${sample_id}" ] || { echo "No row ${SLURM_ARRAY_TASK_ID} in ${BULK_SAMPLES_TSV}"; exit 1; }
out="${COUNTS_BULK}/${sample_id}"; mkdir -p "${out}"
if [ -s "${out}/fastp.json" ]; then echo "==== SKIP ${sample_id} (fastp.json exists) ===="; exit 0; fi

# all lanes of this sample, concatenated on the fly
r1=$(ls "${BULK_FASTQ_DIR}/${fq}"_S*_R1_*.fastq.gz | sort | tr '\n' ' ')
[ -n "${r1}" ] || { echo "!! no R1 files for prefix ${fq}"; exit 1; }
echo "==== fastp ${sample_id}: ${r1} ===="
if [ "${BULK_PAIRED}" = "1" ]; then
  r2=$(ls "${BULK_FASTQ_DIR}/${fq}"_S*_R2_*.fastq.gz | sort | tr '\n' ' ')
  fastp --thread "${SLURM_CPUS_PER_TASK}" \
        -i <(cat ${r1}) -I <(cat ${r2}) \
        -o "${out}/trimmed_R1.fastq.gz" -O "${out}/trimmed_R2.fastq.gz" \
        --detect_adapter_for_pe --trim_poly_g --length_required 30 \
        -j "${out}/fastp.json" -h "${out}/fastp.html" -R "${sample_id}"
else
  fastp --thread "${SLURM_CPUS_PER_TASK}" -i <(cat ${r1}) -o "${out}/trimmed_R1.fastq.gz" \
        --trim_poly_g --length_required 30 \
        -j "${out}/fastp.json" -h "${out}/fastp.html" -R "${sample_id}"
fi
echo "==== done: ${out} ===="
