#!/bin/bash
#SBATCH --account=nereus
# (fallback account; submit scripts pass --account=${PIRG} from config.sh, which overrides it)
#SBATCH --partition=compute
#SBATCH --job-name=stage_md5
#SBATCH --output=../logs/%x_%j.out
#SBATCH --error=../logs/%x_%j.err
#SBATCH --time=08:00:00
#SBATCH --nodes=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=8G
# -----------------------------------------------------------------------------
# 00_stage_check.sbatch - the checksum half of the stage check, on a compute node
#
# In plain words:
#   Computing md5 sums of a sequencing delivery takes hours and must not run on
#   a login node. 00_stage_check.sh submits this job after its own quick checks;
#   it verifies GC3F's checksum files when they exist, writes our own manifest,
#   and leaves a marker file that the submit scripts look for.
#
# Usage: sbatch 00_stage_check.sbatch [rna|atac|bulk|bulk_atac]   (00_stage_check.sh does it)
# Out: ${FASTQ_DIR}/fastq_manifest.md5, ${FASTQ_DIR}/.stage_check_ok
# -----------------------------------------------------------------------------
set -euo pipefail
cd "${SLURM_SUBMIT_DIR:-$(dirname "$0")}"
export SLURM_SUBMIT_DIR="$PWD"
source ../config/config.sh
mode="${1:-rna}"
case "${mode}" in
  atac)      FASTQ_DIR="${ATAC_FASTQ_DIR}" ;;
  bulk)      FASTQ_DIR="${BULK_FASTQ_DIR}" ;;
  bulk_atac) FASTQ_DIR="${BATAC_FASTQ_DIR}" ;;
  rna) ;;
  *) echo "usage: $0 [atac|bulk|bulk_atac]"; exit 1 ;;
esac
cd "${FASTQ_DIR}"
rm -f .stage_check_ok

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

rec="${FASTQ_DIR}/delivery_record.txt"
if [ -s "${rec}" ] && ! grep -qE "^md5_verified=[^ #]" "${rec}"; then
  sed -i "s/^md5_verified=.*/md5_verified=$(date +%F)/" "${rec}" 2>/dev/null && echo "== recorded md5_verified=$(date +%F) in delivery_record.txt"
fi
date -Is > .stage_check_ok
echo "== checksums done (${mode}); marker ${FASTQ_DIR}/.stage_check_ok"
