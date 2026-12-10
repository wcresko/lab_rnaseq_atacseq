#!/bin/bash
#SBATCH --account=nereus
# (fallback account; submit scripts pass --account=${PIRG} from config.sh, which overrides it)
#SBATCH --partition=compute
#SBATCH --job-name=batac_peaks
#SBATCH --output=../logs/%x_%j.out
#SBATCH --error=../logs/%x_%j.err
#SBATCH --time=08:00:00
#SBATCH --nodes=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
# -----------------------------------------------------------------------------
# Step BA03 - peaks and a counts matrix for every bulk ATAC sample at once.
#   ATAC_BULK_PEAKS=macs3  : MACS3 per sample (-f BAMPE, -q BATAC_MACS_Q, same
#                            genome size as the scATAC track) -> consensus = peaks
#                            found in >= BATAC_CONSENSUS_MIN samples (bedtools)
#   ATAC_BULK_PEAKS=genrich: Genrich -j (ATAC mode) on all replicates together,
#                            mito contigs excluded (-e), as in Healey et al. 2026
#   ATAC_BULK_PEAKS=both   : both; BA04 tests the MACS3 consensus set
#   then featureCounts (subread) counts fragments per peak per sample.
#
# In plain words:
#   Finds the open-chromatin regions (peaks) and counts how many fragments of
#   each sample fall in each. The peaks x samples table is to bulk ATAC what the
#   gene counts table is to bulk RNA-seq: everything statistical starts from it.
#
# In:  ${COUNTS_BATAC}/<sample_id>/filtered.bam
# Out: ${COUNTS_BATAC}/peaks/ (macs3/<sample>_peaks.narrowPeak, consensus_peaks.bed,
#      genrich_peaks.narrowPeak, peaks.saf, counts_peaks.tsv, counts_peaks.tsv.summary)
# Checkpoint: skipped when counts_peaks.tsv exists.
# -----------------------------------------------------------------------------
set -euo pipefail
source "${SLURM_SUBMIT_DIR}/../config/config.sh"
source "${SLURM_SUBMIT_DIR}/wf_env.sh"; use_env "${BULK_ENV}" "${BULK_CONTAINER:-}" BA03_bulk_atac_peaks.sbatch
T="${SLURM_CPUS_PER_TASK}"; mode=$(echo "${ATAC_BULK_PEAKS:-macs3}" | tr 'A-Z' 'a-z')
pk="${COUNTS_BATAC}/peaks"; mkdir -p "${pk}/macs3"; cd "${pk}"
if [ -s counts_peaks.tsv ]; then echo "==== SKIP BA03 (counts_peaks.tsv exists) ===="; exit 0; fi
samples=$(tail -n +2 "${BATAC_SAMPLES_TSV}" | tr -d '\r' | cut -f1 | grep .)
bams=""; for s in ${samples}; do [ -s "${COUNTS_BATAC}/${s}/filtered.bam" ] || { echo "!! missing ${s}/filtered.bam"; exit 1; }; bams="${bams} ${COUNTS_BATAC}/${s}/filtered.bam"; done
gsize="${ATAC_GENOME_SIZE:-}"; [ -n "${gsize}" ] || gsize=$(awk '{s+=$2} END{printf "%d", s*0.8}' "${BOWTIE2_INDEX}.chrom.sizes")
cat "${BATAC_SAMPLES_TSV}" > samples_used.tsv

if [ "${mode}" = "macs3" ] || [ "${mode}" = "both" ]; then
  for s in ${samples}; do
    echo "==== MACS3 ${s} ===="
    macs3 callpeak -t "${COUNTS_BATAC}/${s}/filtered.bam" -f BAMPE -g "${gsize}" -n "${s}" --outdir macs3 \
          -q "${BATAC_MACS_Q}" --keep-dup all --nomodel 2> "macs3/${s}.log"
    echo "${s}: $(wc -l < macs3/${s}_peaks.narrowPeak) peaks"
  done
  # consensus: merge all peaks, keep merged regions supported by >= BATAC_CONSENSUS_MIN samples
  cat macs3/*_peaks.narrowPeak | cut -f1-3 | sort -k1,1 -k2,2n > all_macs3.bed
  bedtools merge -i all_macs3.bed > merged.bed
  for s in ${samples}; do cut -f1-3 "macs3/${s}_peaks.narrowPeak" | sort -k1,1 -k2,2n | bedtools intersect -u -a merged.bed -b - > "merged_in_${s}.bed"; done
  cat merged_in_*.bed | sort -k1,1 -k2,2n | uniq -c | awk -v m="${BATAC_CONSENSUS_MIN}" '$1>=m{print $2"\t"$3"\t"$4}' > consensus_peaks.bed
  rm -f merged_in_*.bed all_macs3.bed merged.bed
  echo "consensus (>= ${BATAC_CONSENSUS_MIN} samples): $(wc -l < consensus_peaks.bed) peaks"
  # BATAC_IDR=1: irreproducible discovery rate between every pair of replicates of a condition
  # (the ENCODE reproducibility test); idr/idr_summary.tsv counts peaks passing IDR < 0.05
  if [ "${BATAC_IDR:-0}" = "1" ]; then
    if command -v idr >/dev/null 2>&1; then
      mkdir -p idr; printf "condition\trep_a\trep_b\tpeaks_a\tpeaks_b\tpassing_idr_0.05\n" > idr/idr_summary.tsv
      ccol=$(head -1 "${BATAC_SAMPLES_TSV}" | tr -d '\r' | tr '\t' '\n' | grep -nx "${DE_FACTOR:-condition}" | cut -d: -f1)
      for cond in $(tail -n +2 "${BATAC_SAMPLES_TSV}" | tr -d '\r' | cut -f"${ccol}" | sort -u); do
        reps=$(tail -n +2 "${BATAC_SAMPLES_TSV}" | tr -d '\r' | awk -F'\t' -v c="${ccol}" -v k="${cond}" '$c==k{print $1}')
        set -- ${reps}
        while [ $# -ge 2 ]; do a=$1; shift
          for b in "$@"; do
            sort -k8,8nr "macs3/${a}_peaks.narrowPeak" > idr/a.narrowPeak; sort -k8,8nr "macs3/${b}_peaks.narrowPeak" > idr/b.narrowPeak
            idr --samples idr/a.narrowPeak idr/b.narrowPeak --input-file-type narrowPeak --rank p.value \
                --output-file "idr/${cond}_${a}_${b}.txt" --soft-idr-threshold 0.05 --plot --log-output-file "idr/${cond}_${a}_${b}.log" || true
            np=$(awk '$5>=540' "idr/${cond}_${a}_${b}.txt" 2>/dev/null | wc -l)
            printf "%s\t%s\t%s\t%s\t%s\t%s\n" "${cond}" "${a}" "${b}" "$(wc -l < macs3/${a}_peaks.narrowPeak)" "$(wc -l < macs3/${b}_peaks.narrowPeak)" "${np}" >> idr/idr_summary.tsv
          done
        done
      done
      rm -f idr/a.narrowPeak idr/b.narrowPeak; echo "==== IDR ===="; cat idr/idr_summary.tsv
    else echo "note: BATAC_IDR=1 but idr is not on PATH (add idr to envs/environment_atac.yml)"; fi
  fi
fi
if [ "${mode}" = "genrich" ] || [ "${mode}" = "both" ]; then
  echo "==== Genrich on all replicates (-j ATAC mode) ===="
  excl=""; [ -n "${ATAC_NON_NUCLEAR:-}" ] && excl="-e ${ATAC_NON_NUCLEAR}"
  nsorted=""; for s in ${samples}; do samtools sort -n -@ "${T}" -o "${s}.nsorted.bam" "${COUNTS_BATAC}/${s}/filtered.bam"; nsorted="${nsorted}${nsorted:+,}${s}.nsorted.bam"; done
  Genrich -t "${nsorted}" -o genrich_peaks.narrowPeak -j -r -q "${BATAC_MACS_Q}" ${excl} -v 2> genrich.log
  rm -f ./*.nsorted.bam
  echo "Genrich: $(wc -l < genrich_peaks.narrowPeak) peaks"
fi
case "${mode}" in
  genrich) cut -f1-3 genrich_peaks.narrowPeak | sort -k1,1 -k2,2n > peaks_for_counts.bed ;;
  macs3|both) cp consensus_peaks.bed peaks_for_counts.bed ;;
  *) echo "ATAC_BULK_PEAKS must be macs3, genrich or both"; exit 1 ;;
esac
awk 'BEGIN{print "GeneID\tChr\tStart\tEnd\tStrand"}{print $1":"$2"-"$3"\t"$1"\t"$2+1"\t"$3"\t+"}' peaks_for_counts.bed > peaks.saf
echo "==== featureCounts over $(wc -l < peaks_for_counts.bed) peaks ===="
featureCounts -T "${T}" -p --countReadPairs -F SAF -a peaks.saf -o counts_peaks.raw ${bams} 2> featureCounts.log
# header: sample ids instead of BAM paths
{ printf "peak"; for s in ${samples}; do printf "\t%s" "${s}"; done; printf "\n"; tail -n +3 counts_peaks.raw | cut -f1,7-; } > counts_peaks.tsv
mv counts_peaks.raw.summary counts_peaks.tsv.summary; rm -f counts_peaks.raw
# FRiP per sample: assigned fragments / all fragments featureCounts saw (ENCODE: > 0.3 ideal, > 0.2 acceptable)
{ printf "sample_id\tfragments_in_peaks\tfragments_total\tfrip\n"
  i=2; for s in ${samples}; do
    awk -v c="$i" -v s="$s" 'NR>1{t+=$c} $1=="Assigned"{a=$c} END{printf "%s\t%d\t%d\t%.4f\n", s, a, t, (t>0)?a/t:0}' counts_peaks.tsv.summary; i=$((i+1)); done; } > frip.tsv
cat frip.tsv
echo "==== wrote ${pk}/counts_peaks.tsv ($(($(wc -l < counts_peaks.tsv)-1)) peaks x $(echo ${samples} | wc -w) samples) ===="
