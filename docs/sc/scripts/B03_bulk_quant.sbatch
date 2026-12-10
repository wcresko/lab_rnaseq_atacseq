#!/bin/bash
#SBATCH --account=nereus
# (fallback account; submit scripts pass --account=${PIRG} from config.sh, which overrides it)
#SBATCH --partition=compute
#SBATCH --job-name=bulk_quant
#SBATCH --output=../logs/%x_%A_%a.out
#SBATCH --error=../logs/%x_%A_%a.err
#SBATCH --time=06:00:00
#SBATCH --nodes=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=48G
# -----------------------------------------------------------------------------
# Step B03 - quantify one bulk sample: salmon (default) or STAR, array per sample.
#
# In plain words:
#   Turns a sample's trimmed reads into counts per gene. salmon does this by
#   selective alignment to the transcripts (fast, with bias correction); the
#   transcript estimates are summed per gene in B04 with tximport. STAR aligns
#   to the genome and counts reads per gene, which also gives a BAM for browsing.
#   Both write to the same place so B04 does not care which was used.
#
# In:  ${COUNTS_BULK}/<sample_id>/trimmed_R*.fastq.gz (B02)
# Out: salmon: ${COUNTS_BULK}/<sample_id>/salmon/quant.sf
#      star:   ${COUNTS_BULK}/<sample_id>/star/ReadsPerGene.out.tab (+ sorted BAM)
# Checkpoint: skipped when the output file exists.
# -----------------------------------------------------------------------------
set -euo pipefail
source "${SLURM_SUBMIT_DIR}/../config/config.sh"
source "${SLURM_SUBMIT_DIR}/wf_env.sh"; use_env "${BULK_ENV}" "${BULK_CONTAINER:-}" B03_bulk_quant.sbatch

line=$(sed -n "$((SLURM_ARRAY_TASK_ID + 1))p" "${BULK_SAMPLES_TSV}" | tr -d '\r')
sample_id=$(echo "${line}" | cut -f1)
[ -n "${sample_id}" ] || { echo "No row ${SLURM_ARRAY_TASK_ID} in ${BULK_SAMPLES_TSV}"; exit 1; }
d="${COUNTS_BULK}/${sample_id}"
r1="${d}/trimmed_R1.fastq.gz"; r2="${d}/trimmed_R2.fastq.gz"
[ -s "${r1}" ] || { echo "!! ${r1} missing: run B02 first"; exit 1; }

if [ "${BULK_QUANT}" = "star" ]; then
  if [ -s "${d}/star/ReadsPerGene.out.tab" ]; then echo "==== SKIP ${sample_id} (STAR done) ===="; exit 0; fi
  mkdir -p "${d}/star"
  reads=("${r1}"); [ "${BULK_PAIRED}" = "1" ] && reads+=("${r2}")
  STAR --runThreadN "${SLURM_CPUS_PER_TASK}" --genomeDir "${BULK_STAR_INDEX}" \
       --readFilesIn "${reads[@]}" --readFilesCommand zcat \
       --outFileNamePrefix "${d}/star/" --outSAMtype BAM SortedByCoordinate \
       --quantMode GeneCounts --outSAMattributes NH HI AS nM NM
  samtools index "${d}/star/Aligned.sortedByCoord.out.bam"
  # strandedness and where reads land (RSeQC), when the tools and a BED12 of genes are available
  if command -v infer_experiment.py >/dev/null 2>&1 && [ -s "${BULK_GENES_BED12:-}" ]; then
    infer_experiment.py -i "${d}/star/Aligned.sortedByCoord.out.bam" -r "${BULK_GENES_BED12}" > "${d}/star/infer_experiment.txt" 2>/dev/null || true
    read_distribution.py -i "${d}/star/Aligned.sortedByCoord.out.bam" -r "${BULK_GENES_BED12}" > "${d}/star/read_distribution.txt" 2>/dev/null || true
    echo "==== RSeQC: $(grep -E 'Fraction of reads explained' "${d}/star/infer_experiment.txt" | tr '\n' ' ') ===="
  else
    echo "note: RSeQC infer_experiment skipped (needs rseqc in the env and BULK_GENES_BED12); B04 checks strandedness from the ReadsPerGene columns instead"
  fi
  echo "==== STAR done: ${d}/star ===="
  exit 0
fi

if [ -s "${d}/salmon/quant.sf" ]; then echo "==== SKIP ${sample_id} (quant.sf exists) ===="; exit 0; fi
if [ "${BULK_PAIRED}" = "1" ]; then
  salmon quant -i "${SALMON_INDEX}" -l "${BULK_LIBTYPE}" -1 "${r1}" -2 "${r2}" \
               -p "${SLURM_CPUS_PER_TASK}" --validateMappings --gcBias --seqBias \
               -o "${d}/salmon"
else
  salmon quant -i "${SALMON_INDEX}" -l "${BULK_LIBTYPE}" -r "${r1}" \
               -p "${SLURM_CPUS_PER_TASK}" --validateMappings --seqBias -o "${d}/salmon"
fi
echo "==== salmon done: ${d}/salmon  (mapping rate: $(grep -o '"percent_mapped": [0-9.]*' "${d}/salmon/aux_info/meta_info.json")) ===="
# what salmon inferred about the library: expected_format and the fraction of fragments compatible with it
lf="${d}/salmon/lib_format_counts.json"
echo "==== strandedness: $(grep -o '"expected_format": "[A-Z]*"' "${lf}") $(grep -o '"compatible_fragment_ratio": [0-9.]*' "${lf}") (B04 stops when the ratio is below BULK_MIN_COMPATIBLE) ===="
