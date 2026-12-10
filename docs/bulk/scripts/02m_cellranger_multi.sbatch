#!/bin/bash
#SBATCH --account=nereus
# (fallback account; submit scripts pass --account=${PIRG} from config.sh, which overrides it)
#SBATCH --partition=compute
#SBATCH --job-name=cr_multi
#SBATCH --output=../logs/%x_%A_%a.out
#SBATCH --error=../logs/%x_%A_%a.err
#SBATCH --time=24:00:00
#SBATCH --nodes=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=128G
# -----------------------------------------------------------------------------
# Step 02m - cellranger multi, ONE ARRAY TASK PER GEM WELL (MULTIPLEX = cellplex | ocm | hto)
#
# In plain words:
#   When several samples were tagged (CellPlex CMOs, GEM-X On-Chip Multiplexing
#   barcodes, or antibody hashtags) and loaded on one 10x well, cellranger multi
#   counts the well once and splits the cells by tag. This job builds the multi
#   config from samples.tsv for one well, runs it, and then lays out each sample's
#   matrices under ${COUNTS}/<sample_id>/outs/ exactly where 03 expects them, so
#   nothing downstream knows the difference.
#
# samples.tsv columns used: sample_id, fastq_sample (GEX FASTQ prefix, the same for every
#   sample of a well), multiplex_library (FASTQ prefix of the tag library), cmo_id (the tag:
#   CMO301.., OB1.., or the hashtag name from HTO_FEATURE_REF)
# Out: ${COUNTS}/<gem>/outs/ (the multi run) + per-sample links ${COUNTS}/<sample_id>/outs/
# Checkpoint: skipped when ${COUNTS}/<gem>/outs/per_sample_outs exists.
# Submit FROM scripts/ (submit_all.sh does it when MULTIPLEX != none).
# -----------------------------------------------------------------------------
set -euo pipefail
source "${SLURM_SUBMIT_DIR}/../config/config.sh"
mode=$(echo "${MULTIPLEX:-none}" | tr 'A-Z' 'a-z')
[ "${mode}" != "none" ] || { echo "MULTIPLEX=none - use 02_cellranger_count.sbatch"; exit 0; }

hdr=$(head -1 "${SAMPLES_TSV}" | tr -d '\r')
col() { echo "${hdr}" | tr '\t' '\n' | grep -nx "$1" | cut -d: -f1; }
c_id=$(col sample_id); c_fq=$(col fastq_sample); c_ml=$(col multiplex_library); c_tag=$(col cmo_id)
[ -n "${c_ml}" ] && [ -n "${c_tag}" ] || { echo "!! samples.tsv needs multiplex_library and cmo_id columns for MULTIPLEX=${mode}"; exit 1; }
wells=$(tail -n +2 "${SAMPLES_TSV}" | tr -d '\r' | cut -f"${c_fq}" | awk 'NF' | awk '!s[$0]++')
gem=$(echo "${wells}" | sed -n "${SLURM_ARRAY_TASK_ID}p")
[ -n "${gem}" ] || { echo "No well ${SLURM_ARRAY_TASK_ID}"; exit 1; }
gem_id=$(echo "${gem}" | tr -c 'A-Za-z0-9_\n' '_')
if [ -d "${COUNTS}/${gem_id}/outs/per_sample_outs" ]; then echo "==== SKIP well ${gem} (per_sample_outs exists) ===="; exit 0; fi
mkdir -p "${COUNTS}"; cd "${COUNTS}"

case "${mode}" in
  cellplex) ftype="Multiplexing Capture"; idcol="cmo_ids" ;;
  ocm)      ftype="Multiplexing Capture"; idcol="ocm_barcode_ids" ;;
  hto)      ftype="Antibody Capture";     idcol="hashtag_ids"
            [ -s "${HTO_FEATURE_REF:-}" ] || { echo "!! MULTIPLEX=hto needs HTO_FEATURE_REF (10x feature reference CSV)"; exit 1; } ;;
  *) echo "MULTIPLEX must be none, cellplex, ocm or hto"; exit 1 ;;
esac
rows=$(tail -n +2 "${SAMPLES_TSV}" | tr -d '\r' | awk -F'\t' -v w="${gem}" -v i="${c_id}" -v t="${c_tag}" -v f="${c_fq}" '$f==w{print $i","$t}')
ml=$(tail -n +2 "${SAMPLES_TSV}" | tr -d '\r' | awk -F'\t' -v w="${gem}" -v m="${c_ml}" -v f="${c_fq}" '$f==w{print $m; exit}')
cfg="${COUNTS}/${gem_id}_multi_config.csv"
{
  echo "[gene-expression]"; echo "reference,${CR_REF}"; echo "create-bam,true"
  echo "include-introns,${CR_INCLUDE_INTRONS:-true}"; echo "expect-cells,${EXPECT_CELLS}"
  [ "${mode}" = "hto" ] && { echo; echo "[feature]"; echo "reference,${HTO_FEATURE_REF}"; }
  echo; echo "[libraries]"; echo "fastq_id,fastqs,feature_types"
  echo "${gem},${FASTQ_DIR},Gene Expression"; echo "${ml},${FASTQ_DIR},${ftype}"
  echo; echo "[samples]"; echo "sample_id,${idcol}"; echo "${rows}"
} > "${cfg}"
echo "==== cellranger multi: well ${gem} ($(echo "${rows}" | wc -l) samples) ===="; cat "${cfg}"
"${CELLRANGER}" multi --id="${gem_id}" --csv="${cfg}" --localcores="${SLURM_CPUS_PER_TASK}" --localmem=120

# lay each sample out as 02 would have: filtered matrix, metrics and analysis from
# per_sample_outs, the raw (all-droplets) matrix of the well shared by every sample
for s in $(echo "${rows}" | cut -d, -f1); do
  ps="${COUNTS}/${gem_id}/outs/per_sample_outs/${s}"; so="${COUNTS}/${s}/outs"; mkdir -p "${so}"
  ln -sfn "${ps}/count/sample_filtered_feature_bc_matrix" "${so}/filtered_feature_bc_matrix"
  ln -sfn "${ps}/count/sample_filtered_feature_bc_matrix.h5" "${so}/filtered_feature_bc_matrix.h5"
  ln -sfn "${COUNTS}/${gem_id}/outs/multi/count/raw_feature_bc_matrix" "${so}/raw_feature_bc_matrix"
  ln -sfn "${COUNTS}/${gem_id}/outs/multi/count/raw_feature_bc_matrix.h5" "${so}/raw_feature_bc_matrix.h5"
  ln -sfn "${ps}/count/analysis" "${so}/analysis"
  ln -sfn "${ps}/count/sample_alignments.bam" "${so}/possorted_genome_bam.bam"
  ln -sfn "${ps}/count/sample_alignments.bam.bai" "${so}/possorted_genome_bam.bam.bai"
  cp "${ps}/metrics_summary.csv" "${so}/metrics_summary.csv"
  cp "${ps}/web_summary.html" "${so}/web_summary.html"
  printf "cellranger=%s\nmode=multi/%s\nwell=%s\ntag=%s\nreference=%s\n" "${CELLRANGER}" "${mode}" "${gem}" "$(echo "${rows}" | awk -F, -v s="${s}" '$1==s{print $2}')" "${CR_REF}" > "${so}/cellranger_flags_used.txt"
  echo "  ${s}: ${so} (links into ${ps})"
done
echo "==== done: well ${gem}; tag assignment summary: ${COUNTS}/${gem_id}/outs/multi/multiplexing_analysis/ ===="
