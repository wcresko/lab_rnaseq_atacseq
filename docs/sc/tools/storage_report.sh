#!/bin/bash
# tools/storage_report.sh - what is taking the space, and what can go.
#
# In plain words:
#   Prints the size of each part of a run (BAMs, checkpoints, outputs) and of
#   your /projects and /scratch areas, with the age of the newest file on
#   scratch (the 90-day purge clock), and lists the BAMs that KEEP_BAM=0
#   would delete. Run it monthly, or before asking for more quota.
#
# Usage: bash tools/storage_report.sh [WORK] [--log] [--mail]
#   --log   also write ${WORK}/logs/storage_report_<date>.txt
#   --mail  e-mail the report to SLURM_MAIL (config.sh) with `mail`, when available
# Monthly, automatically: tools/storage_report.scrontab (scrontab -e).
set -uo pipefail
src=$(cd "$(dirname "$0")/.." && pwd); export SLURM_SUBMIT_DIR="${src}/scripts"
source "${src}/config/config.sh" 2>/dev/null || true
W=""; do_log=0; do_mail=0
for a in "$@"; do case "$a" in --log) do_log=1 ;; --mail) do_mail=1 ;; *) W="$a" ;; esac; done
W="${W:-${WORK:-$PWD}}"
if [ "${do_log}" = 1 ] || [ "${do_mail}" = 1 ]; then
  rep="${W}/logs/storage_report_$(date +%F).txt"; mkdir -p "${W}/logs"
  bash "$0" "${W}" > "${rep}" 2>&1
  echo "report written to ${rep}"
  [ "${do_mail}" = 1 ] && [ -n "${SLURM_MAIL:-}" ] && command -v mail >/dev/null 2>&1 && mail -s "storage report $(date +%F) ${W}" "${SLURM_MAIL}" < "${rep}"
  exit 0
fi
hs() { du -sh "$1" 2>/dev/null | cut -f1; }
echo "== run: ${W}"
printf "%-10s %s\n" "$(hs "${W}")" "total"
for d in counts counts_atac counts_bulk counts_bulk_atac ref analysis/data analysis/output analysis/atac/data analysis/bulk/data logs; do
  [ -e "${W}/${d}" ] && printf "%-10s %s\n" "$(hs "${W}/${d}")" "${d}"
done
echo; echo "== BAMs (regenerable from FASTQs; KEEP_BAM=0 deletes them after velocyto):"
find "${W}/counts" "${W}/counts_atac" "${W}/counts_bulk" "${W}/counts_bulk_atac" -name '*.bam' -size +1G -printf "%s\t%p\n" 2>/dev/null | awk -F'\t' '{printf "%8.1f GB  %s\n", $1/1073741824, $2}' | sort -rn | head -20
bam_total=$(find "${W}/counts" -name 'possorted_genome_bam.bam' -printf "%s\n" 2>/dev/null | awk '{s+=$1} END{printf "%.1f", s/1073741824}')
echo "   ${bam_total:-0} GB in Cell Ranger BAMs"
looms=$(find "${W}/counts" -path '*velocyto*' -name '*.loom' 2>/dev/null | wc -l); echo "   velocyto looms present: ${looms}"
echo; echo "== checkpoints (regenerable; keep 06_annotated.rds and the final objects):"
ls -lh "${W}/analysis/data" 2>/dev/null | awk 'NR>1{printf "%8s  %s\n", $5, $9}'
echo; echo "== your areas"
for a in "/projects/${PIRG:-nereus}/${USER}" "/scratch/${PIRG:-nereus}/${USER}" "${HOME}"; do
  [ -d "$a" ] && printf "%-10s %s\n" "$(hs "$a")" "$a"
done
if [ -d "/scratch/${PIRG:-nereus}/${USER}" ]; then
  newest=$(find "/scratch/${PIRG:-nereus}/${USER}" -type f -printf "%T@\n" 2>/dev/null | sort -n | tail -1)
  [ -n "${newest}" ] && echo "   scratch: newest file $(( ( $(date +%s) - ${newest%.*} ) / 86400 )) days old (purge at 90 days of no access)"
  bad=$(find "/scratch/${PIRG:-nereus}/${USER}" ! -group "is.racs.pirg.${PIRG:-nereus}" -type f 2>/dev/null | wc -l)
  [ "${bad}" -gt 0 ] && echo "   scratch: ${bad} file(s) not in group is.racs.pirg.${PIRG:-nereus} (chgrp -R is.racs.pirg.${PIRG:-nereus} <folder>)"
fi
command -v quota >/dev/null 2>&1 && { echo; quota -s 2>/dev/null | head -5; }
echo; echo "Lifecycle rules: the computing handbook, Data management: lifecycle"
