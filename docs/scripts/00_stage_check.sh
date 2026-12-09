#!/bin/bash
# =============================================================================
# 00_stage_check.sh — verify the GC3F FASTQ delivery after transfer.
#
# In plain words:
#   Before any computing starts, this script makes sure the sequencing files
#   arrived intact and that the sample sheet and config describe them correctly.
#   A bad transfer or a typo in a sample name found here costs seconds; found
#   inside Cell Ranger it costs a day.
#
# Run on a login node from scripts/:   ./00_stage_check.sh        (scRNA-seq)
#                                       ./00_stage_check.sh atac   (scATAC-seq)
#
# 1. If GC3F shipped checksum files (md5sum.txt / *.md5), verify them —
#    a truncated scp/rsync fails cryptically deep inside cellranger otherwise.
# 2. Either way, write our own manifest (fastq_manifest.md5) for the record.
# 3. Check every fastq_sample prefix in samples.tsv matches real files.
# 4. Check config.sh itself: paths that must exist, the DE design against the
#    sample sheet, and the environment names (the commonest first-run failures).
# =============================================================================
set -euo pipefail
cd "$(dirname "$0")"
export SLURM_SUBMIT_DIR="$PWD"
source ../config/config.sh

# "atac" switches to the scATAC delivery and sample sheet; nothing else changes.
if [ "${1:-}" = "atac" ]; then
  FASTQ_DIR="${ATAC_FASTQ_DIR}"; SAMPLES_TSV="${ATAC_SAMPLES_TSV}"
  echo "== scATAC mode: ${FASTQ_DIR}, ${SAMPLES_TSV}"
fi

# ---- 4. config sanity, before anything is submitted ------------------------------
echo "== config: PIRG=${PIRG} WORK=${WORK} SPECIES=${SPECIES} preset='${SPECIES_PRESET:-}'"
cfg_fail=0
for v in GENOME_FASTA GENOME_GTF CELLRANGER; do
  [ "${1:-}" = "atac" ] && [ "$v" = CELLRANGER ] && v=CELLRANGER_ATAC
  if [ -e "${!v}" ]; then echo "   OK  ${v}=${!v}"
  elif [ "$v" = GENOME_FASTA ] && [ -d "${CR_REF}" ]; then echo "   --  ${v} absent but CR_REF exists (SKIP_REF=1 run)"
  else echo "   !!  ${v}=${!v} does not exist"; cfg_fail=1; fi
done
[ -e "${FASTQ_DIR}" ]   || { echo "   !!  FASTQ_DIR=${FASTQ_DIR} does not exist"; cfg_fail=1; }
[ -s "${SAMPLES_TSV}" ] || { echo "   !!  SAMPLES_TSV=${SAMPLES_TSV} missing or empty"; cfg_fail=1; }
for f in ORTHOLOG_TABLE CC_GENES_TSV MITO_GENES_FILE CELLTYPE_MAP MARKER_SETS_TSV EGGNOG_ANNOTATIONS; do
  [ -n "${!f:-}" ] && [ ! -e "${!f}" ] && { echo "   !!  ${f}=${!f} is set but does not exist"; cfg_fail=1; }
done
if [ -s "${SAMPLES_TSV}" ]; then
  hdr=$(head -1 "${SAMPLES_TSV}" | tr -d '\r')
  for col in sample_id fastq_sample ${DE_FACTOR}; do
    echo "${hdr}" | tr '\t' '\n' | grep -qx "${col}" || { echo "   !!  samples.tsv has no '${col}' column (DE_FACTOR=${DE_FACTOR}, DE_DESIGN='${DE_DESIGN}')"; cfg_fail=1; }
  done
  # every term in DE_DESIGN must be a sample-sheet column
  for term in $(echo "${DE_DESIGN}" | tr '~+*:' '    '); do
    echo "${hdr}" | tr '\t' '\n' | grep -qx "${term}" || { echo "   !!  DE_DESIGN term '${term}' is not a samples.tsv column"; cfg_fail=1; }
  done
  n=$(($(grep -c . "${SAMPLES_TSV}") - 1))
  echo "   design: ${DE_DESIGN} on ${n} sample(s); levels of ${DE_FACTOR}: $(tail -n +2 "${SAMPLES_TSV}" | tr -d '\r' | awk -F'\t' -v c="$(echo "${hdr}" | tr '\t' '\n' | grep -nx "${DE_FACTOR}" | cut -d: -f1)" '{print $c}' | sort | uniq -c | awk '{printf "%s(%s) ", $2, $1}')"
  [ "$n" -lt 2 ] && echo "   note: <2 samples, 07/08 will be skipped"
fi
if command -v conda >/dev/null 2>&1 || module load "${CONDA_MODULE}" 2>/dev/null; then
  for e in R_ENV PY_ENV; do
    conda env list 2>/dev/null | awk '{print $1}' | grep -qx "${!e}" && echo "   OK  conda env ${!e}" || echo "   ??  conda env ${!e} (${e}) not found - build it from envs/ before submitting"
  done
fi
[ $cfg_fail -eq 0 ] || { echo "!! config problems above - fix config/config.sh before submitting"; exit 1; }
echo "== config OK"

cd "${FASTQ_DIR}"
echo "== FASTQ files in ${FASTQ_DIR}: $(ls *.fastq.gz 2>/dev/null | wc -l)"

shopt -s nullglob
sums=(md5sum*.txt *.md5 MD5*.txt checksums*.txt)
if [ ${#sums[@]} -gt 0 ]; then
  echo "== verifying delivered checksums: ${sums[*]}"
  fail=0
  for f in "${sums[@]}"; do md5sum -c "$f" --quiet || fail=1; done
  [ $fail -eq 0 ] && echo "== ALL CHECKSUMS OK" || { echo "!! CHECKSUM FAILURES - re-transfer before proceeding"; exit 1; }
else
  echo "== no checksum file in delivery - computing our own manifest"
fi
md5sum *.fastq.gz > fastq_manifest.md5
echo "== wrote ${FASTQ_DIR}/fastq_manifest.md5"

echo "== matching samples.tsv prefixes to files:"
ok=1
# Read from process substitution, not a pipe: a piped while-loop runs in a
# subshell, so ok=0 set inside it would be lost and a mismatch never failed.
while IFS=$'\t' read -r sid fq rest; do
  n=$(ls "${fq}"_S*_R1_*.fastq.gz 2>/dev/null | wc -l)
  if [ "$n" -gt 0 ]; then echo "   OK  ${sid}: ${n} R1 file(s) for prefix '${fq}'"
  else echo "   !!  ${sid}: NO files match prefix '${fq}'"; ok=0; fi
done < <(tail -n +2 "${SAMPLES_TSV}" | tr -d '\r')
[ "$ok" -eq 1 ] || { echo "!! samples.tsv prefixes without FASTQs - fix the sample sheet or FASTQ directory before running counts"; exit 1; }
echo "== stage check complete"
