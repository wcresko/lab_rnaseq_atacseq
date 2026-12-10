#!/bin/bash
#SBATCH --account=nereus
# (fallback account; submit scripts pass --account=${PIRG} from config.sh, which overrides it)
#SBATCH --partition=compute
#SBATCH --job-name=contam_screen
#SBATCH --output=../logs/%x_%A_%a.out
#SBATCH --error=../logs/%x_%A_%a.err
#SBATCH --time=06:00:00
#SBATCH --nodes=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --array=1-4
# -----------------------------------------------------------------------------
# tools/contamination_screen.sbatch - what else is in the library? One array
# task per sample; a subsample of R2 reads is screened against the genome plus
# whatever lives in ${CONTAM_DB}: FastQ Screen (fastq_screen.conf listing bowtie2
# indexes of e.g. food algae, bacteria, human, PhiX) and/or Kraken2 (a db folder).
# Submitted by submit_all.sh when CONTAM_SCREEN=1, or by hand:
#   sbatch --array=1-N ../tools/contamination_screen.sbatch     (from scripts/)
#
# In plain words:
#   A Daphnia gut carries algae and bacteria; a pooled embryo prep can carry a
#   second species; any library can carry a human read fraction. Low mapping
#   rates in 02 are explained here rather than guessed at. The result is a
#   per-sample table of where the reads went, and a MultiQC page.
#
# Out: ${OUT}/contamination/<sample_id>/ (fastq_screen.txt/html, kraken2.report),
#      ${OUT}/contamination/summary.tsv (after the last task), multiqc/
# -----------------------------------------------------------------------------
set -euo pipefail
source "${SLURM_SUBMIT_DIR}/../config/config.sh"
source "${SLURM_SUBMIT_DIR}/wf_env.sh"; use_env "${BULK_ENV}" "${BULK_CONTAINER:-}" ../tools/contamination_screen.sbatch
T="${SLURM_CPUS_PER_TASK}"; N="${CONTAM_READS:-1000000}"
line=$(sed -n "$((SLURM_ARRAY_TASK_ID + 1))p" "${SAMPLES_TSV}" | tr -d '\r')
sample_id=$(echo "${line}" | cut -f1); fq=$(echo "${line}" | cut -f2)
[ -n "${sample_id}" ] || { echo "No row ${SLURM_ARRAY_TASK_ID} in ${SAMPLES_TSV}"; exit 1; }
od="${OUT}/contamination/${sample_id}"; mkdir -p "${od}"; cd "${od}"
r2=$(ls "${FASTQ_DIR}/${fq}"_S*_R2_*.fastq.gz | head -1)   # R2 = cDNA read in 10x 3'
[ -n "${r2}" ] || { echo "!! no R2 for ${fq}"; exit 1; }
zcat "${r2}" | head -n $((N * 4)) | gzip -1 > sub_R2.fastq.gz
echo "==== ${sample_id}: ${N} reads from $(basename "${r2}") ===="
ran=0
if [ -s "${CONTAM_DB}/fastq_screen.conf" ] && command -v fastq_screen >/dev/null 2>&1; then
  fastq_screen --conf "${CONTAM_DB}/fastq_screen.conf" --threads "${T}" --aligner bowtie2 --outdir "${od}" sub_R2.fastq.gz; ran=1
fi
if [ -s "${CONTAM_DB}/kraken2/hash.k2d" ] && command -v kraken2 >/dev/null 2>&1; then
  kraken2 --db "${CONTAM_DB}/kraken2" --threads "${T}" --gzip-compressed --report kraken2.report --output /dev/null sub_R2.fastq.gz; ran=1
  echo "top kraken2 taxa:"; sort -k1,1nr kraken2.report | head -15
fi
# always: fraction mapping to our own genome (bowtie2 index from BA01 if present, else skip)
if [ -s "${BOWTIE2_INDEX}.1.bt2" ]; then
  bowtie2 -p "${T}" --very-fast -x "${BOWTIE2_INDEX}" -U sub_R2.fastq.gz -S /dev/null 2> genome_bowtie2.log; ran=1
  echo "genome: $(grep 'overall alignment rate' genome_bowtie2.log)"
fi
[ "${ran}" = "1" ] || { echo "!! nothing to screen against: put fastq_screen.conf and/or kraken2/ under ${CONTAM_DB} (learn/species/daphnia#contamination)"; exit 1; }
rm -f sub_R2.fastq.gz
# last task: one summary + MultiQC
if [ "${SLURM_ARRAY_TASK_ID}" = "${SLURM_ARRAY_TASK_MAX:-$SLURM_ARRAY_TASK_ID}" ]; then
  sleep 30
  { printf "sample_id\tgenome_alignment_rate\tfastq_screen\tkraken2_top\n"
    for d in "${OUT}/contamination"/*/; do s=$(basename "$d")
      g=$(grep -o '^[0-9.]*%' "$d/genome_bowtie2.log" 2>/dev/null | tail -1)
      scr=$(find "$d" -maxdepth 1 -name '*_screen.txt' | head -1)
      fs=$( [ -n "${scr}" ] && awk 'NR>2 && NF>=4 && $1!="%Hit_no_genomes:"{printf "%s=%.1f%% ", $1, 100-$4}' "${scr}" 2>/dev/null)
      kr=$( [ -f "$d/kraken2.report" ] && sort -k1,1nr "$d/kraken2.report" | awk '$4=="S"||$4=="G"{printf "%s(%s%%) ", $6, $1; if(++n>=3) exit}' )
      printf "%s\t%s\t%s\t%s\n" "$s" "${g:-NA}" "${fs:-NA}" "${kr:-NA}"; done; } > "${OUT}/contamination/summary.tsv"
  multiqc -q -f -o "${OUT}/contamination/multiqc" "${OUT}/contamination" || true
  cat "${OUT}/contamination/summary.tsv"
fi
echo "==== done: ${od} ===="
