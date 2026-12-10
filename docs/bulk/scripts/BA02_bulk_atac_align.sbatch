#!/bin/bash
#SBATCH --account=nereus
# (fallback account; submit scripts pass --account=${PIRG} from config.sh, which overrides it)
#SBATCH --partition=compute
#SBATCH --job-name=batac_align
#SBATCH --output=../logs/%x_%A_%a.out
#SBATCH --error=../logs/%x_%A_%a.err
#SBATCH --time=12:00:00
#SBATCH --nodes=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=48G
# -----------------------------------------------------------------------------
# Step BA02 - bulk ATAC alignment and filtering, one array task per sample:
#   fastp -> bowtie2 (--very-sensitive -X BATAC_MAX_FRAG) -> drop MAPQ < BATAC_MIN_MAPQ,
#   unmapped, non-nuclear contigs (ATAC_NON_NUCLEAR) -> mark + remove duplicates
#   (Picard, samtools markdup fallback) -> fragment-size and TSS-enrichment QC.
#   This is the Healey et al. 2026 recipe (bowtie2, mito removal, q10, Picard dedup).
#
# In plain words:
#   Turns each sample's reads into one clean BAM of unique, well-mapped nuclear
#   fragments, and writes the three numbers that decide whether the library is
#   good: fraction of reads in mitochondria, duplication rate and TSS enrichment
#   (how much more signal sits at gene starts than in the background). Look at
#   those before anything downstream.
#
# In:  ${BATAC_FASTQ_DIR}/<fastq_sample>_S*_R1_001.fastq.gz + R2
# Out: ${COUNTS_BATAC}/<sample_id>/filtered.bam (+.bai), qc.tsv, fragment_sizes.txt,
#      tss_enrichment.txt, fastp.json/html, picard_dup_metrics.txt, bowtie2.log
# Checkpoint: skipped when filtered.bam.bai exists. Submit via submit_bulk_atac.sh.
# -----------------------------------------------------------------------------
set -euo pipefail
source "${SLURM_SUBMIT_DIR}/../config/config.sh"
source "${SLURM_SUBMIT_DIR}/wf_env.sh"; use_env "${BULK_ENV}" "${BULK_CONTAINER:-}" BA02_bulk_atac_align.sbatch
T="${SLURM_CPUS_PER_TASK}"
line=$(sed -n "$((SLURM_ARRAY_TASK_ID + 1))p" "${BATAC_SAMPLES_TSV}" | tr -d '\r')
sample_id=$(echo "${line}" | cut -f1); fq=$(echo "${line}" | cut -f2)
[ -n "${sample_id}" ] || { echo "No row ${SLURM_ARRAY_TASK_ID} in ${BATAC_SAMPLES_TSV}"; exit 1; }
out="${COUNTS_BATAC}/${sample_id}"; mkdir -p "${out}"; cd "${out}"
if [ -s filtered.bam.bai ]; then echo "==== SKIP ${sample_id} (filtered.bam exists) ===="; exit 0; fi

r1=$(ls "${BATAC_FASTQ_DIR}/${fq}"_S*_R1_*.fastq.gz | sort | tr '\n' ' ')
r2=$(ls "${BATAC_FASTQ_DIR}/${fq}"_S*_R2_*.fastq.gz | sort | tr '\n' ' ')
[ -n "${r1}" ] && [ -n "${r2}" ] || { echo "!! need paired R1/R2 for ${fq}"; exit 1; }
echo "==== fastp ${sample_id} ===="
fastp --thread "${T}" -i <(cat ${r1}) -I <(cat ${r2}) -o trimmed_R1.fastq.gz -O trimmed_R2.fastq.gz \
      --detect_adapter_for_pe --trim_poly_g --length_required 25 -j fastp.json -h fastp.html -R "${sample_id}"

echo "==== bowtie2 ${sample_id} (-X ${BATAC_MAX_FRAG}) ===="
bowtie2 --very-sensitive -X "${BATAC_MAX_FRAG}" --no-mixed --no-discordant -p "${T}" \
        -x "${BOWTIE2_INDEX}" -1 trimmed_R1.fastq.gz -2 trimmed_R2.fastq.gz 2> bowtie2.log \
  | samtools sort -@ "${T}" -m 1500M -o aligned.bam -
samtools index aligned.bam
total=$(samtools view -c -F 0x904 aligned.bam)

# non-nuclear contigs (mito): count, then exclude by name
mito_reads=0; keep_contigs=$(cut -f1 "${BOWTIE2_INDEX}.chrom.sizes")
if [ -n "${ATAC_NON_NUCLEAR:-}" ]; then
  for c in ${ATAC_NON_NUCLEAR//,/ }; do
    n=$(samtools view -c aligned.bam "${c}" 2>/dev/null || echo 0); mito_reads=$((mito_reads + n))
    keep_contigs=$(echo "${keep_contigs}" | grep -vx "${c}" || true)
  done
fi
echo "==== filter MAPQ>=${BATAC_MIN_MAPQ}, proper pairs, nuclear contigs ===="
samtools view -@ "${T}" -b -q "${BATAC_MIN_MAPQ}" -f 0x2 -F 0x904 aligned.bam ${keep_contigs} > nuclear.bam
samtools index nuclear.bam

echo "==== duplicates ===="
# ENCODE library complexity on the filtered, not yet deduplicated pairs: distinct fragment
# positions / total (NRF), fragments seen once / distinct (PBC1), seen once / seen twice (PBC2)
read -r nrf pbc1 pbc2 < <(samtools view -f 0x42 nuclear.bam | awk '{print $3"\t"$4"\t"$9}' | sort -S 2G | uniq -c \
  | awk '{m0++; mt+=$1; if($1==1)m1++; if($1==2)m2++} END{printf "%.3f %.3f %.3f\n", (mt>0)?m0/mt:0, (m0>0)?m1/m0:0, (m2>0)?m1/m2:0}')
echo "NRF=${nrf} PBC1=${pbc1} PBC2=${pbc2} (ENCODE: NRF > 0.9, PBC1 > 0.9, PBC2 > 3 ideal; < 0.7, < 0.7, < 1 severe bottlenecking)"

if command -v picard >/dev/null 2>&1; then
  picard -Xmx32g MarkDuplicates I=nuclear.bam O=dedup.bam M=picard_dup_metrics.txt REMOVE_DUPLICATES=true VALIDATION_STRINGENCY=LENIENT QUIET=true
  dup_rate=$(awk 'f&&$0!=""&&$1!~/^#/{print $9; exit} /^LIBRARY/{f=1}' picard_dup_metrics.txt)
else
  samtools collate -@ "${T}" -O nuclear.bam | samtools fixmate -m - - | samtools sort -@ "${T}" - \
    | samtools markdup -r -@ "${T}" -f markdup_stats.txt - dedup.bam
  dup_rate=$(awk -F': ' '/DUPLICATE TOTAL/{d=$2} /^READ:/{r=$2} END{if(r>0) printf "%.4f", d/r; else print "NA"}' markdup_stats.txt)
fi
if [ -n "${BATAC_BLACKLIST:-}" ] && [ -s "${BATAC_BLACKLIST}" ]; then
  bedtools intersect -v -abam dedup.bam -b "${BATAC_BLACKLIST}" > filtered.bam
else mv dedup.bam filtered.bam; fi
samtools index filtered.bam
final=$(samtools view -c filtered.bam)

echo "==== QC: fragment sizes and TSS enrichment ===="
samtools view -f 0x42 filtered.bam | awk '{t=$9; if(t<0)t=-t; if(t>0 && t<=1000) h[t]++} END{for(i=1;i<=1000;i++) print i"\t"(h[i]+0)}' > fragment_sizes.txt
# TSS enrichment: coverage in 2 kb around TSSs from the GTF, normalised to the flanks (ENCODE style)
tss_bed=$(dirname "${BOWTIE2_INDEX}")/tss.bed
if [ ! -s "${tss_bed}" ]; then
  awk -F'\t' '$3=="transcript"||$3=="gene"{if($7=="+")p=$4;else p=$5; if(p>1000) print $1"\t"(p-1000)"\t"(p+1000)}' "${GENOME_GTF}" | sort -u > "${tss_bed}"; fi
samtools view -b filtered.bam | bedtools bamtobed -i - | awk '{m=int(($2+$3)/2); print $1"\t"m"\t"m+1}' > cuts.bed
bedtools intersect -a "${tss_bed}" -b cuts.bed -wa -wb | awk '{d=$5-$2; if(d>=0&&d<2000) h[int(d/10)]++} END{for(i=0;i<200;i++) print i*10-1000"\t"(h[i]+0)}' > tss_profile.txt
tss=$(awk 'NR<=10||NR>190{f+=$2;nf++} NR>=96&&NR<=104{c+=$2;nc++} END{if(f>0&&nf>0) printf "%.2f", (c/nc)/(f/nf); else print "NA"}' tss_profile.txt)
rm -f cuts.bed aligned.bam aligned.bam.bai nuclear.bam nuclear.bam.bai
[ "${KEEP_BAM:-1}" = "1" ] || echo "note: filtered.bam kept (BA03 needs it); delete after peaks if space is short"
printf "sample_id\ttotal_mapped\tmito_reads\tfrac_mito\tdup_rate\tfinal_reads\ttss_enrichment\tNRF\tPBC1\tPBC2\n%s\t%s\t%s\t%.4f\t%s\t%s\t%s\t%s\t%s\t%s\n" \
  "${sample_id}" "${total}" "${mito_reads}" "$(awk -v a="${mito_reads}" -v b="${total}" 'BEGIN{print (b>0)?a/b:0}')" "${dup_rate}" "${final}" "${tss}" "${nrf}" "${pbc1}" "${pbc2}" > qc.tsv
cat qc.tsv
