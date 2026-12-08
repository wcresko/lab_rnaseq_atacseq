#!/bin/bash
# =============================================================================
# 00_stage_check.sh — verify the GC3F FASTQ delivery after transfer.
# Run on a login node from scripts/:   ./00_stage_check.sh        (scRNA-seq)
#                                       ./00_stage_check.sh atac   (scATAC-seq)
#
# 1. If GC3F shipped checksum files (md5sum.txt / *.md5), verify them —
#    a truncated scp/rsync fails cryptically deep inside cellranger otherwise.
# 2. Either way, write our own manifest (fastq_manifest.md5) for the record.
# 3. Check every fastq_sample prefix in samples.tsv matches real files.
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
