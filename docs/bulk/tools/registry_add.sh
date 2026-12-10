#!/bin/bash
# tools/registry_add.sh - add a run to the lab's run registry, or update its status.
#
# In plain words:
#   One row per run, in two places: the lab's shared registry on Talapas
#   (${LAB_SHARED}/registry/runs.tsv) and this checkout's runs/registry.tsv.
#   Asks for each field, or takes them as options. Never deletes a row.
#
# Usage, from the workflow folder:
#   bash tools/registry_add.sh                                   # interactive
#   bash tools/registry_add.sh --run-id X --species Y --tissue Z --track rna ...
#   bash tools/registry_add.sh --status analysed [--run-id X]    # update status
set -euo pipefail
src=$(cd "$(dirname "$0")/.." && pwd)
export SLURM_SUBMIT_DIR="${src}/scripts"
source "${src}/config/config.sh" 2>/dev/null || true
cols=(run_id species tissue track owner gc3f_job delivery_date raw_path work_path n_samples pipeline_version status geo_accession notes)
declare -A v
v[owner]="${USER:-}"; v[pipeline_version]=$(cat "${src}/VERSION" 2>/dev/null || echo "")
v[work_path]="${WORK:-}"; v[run_id]=$(basename "${WORK:-}"); v[species]="${SPECIES:-}"; v[status]=running
v[raw_path]="${FASTQ_DIR:-}"; v[delivery_date]=$(date +%F)
[ -s "${SAMPLES_TSV:-}" ] && v[n_samples]=$(($(grep -c . "${SAMPLES_TSV}") - 1))
update=0
while [ $# -gt 0 ]; do
  case "$1" in
    --status) v[status]="$2"; update=1; shift 2 ;;
    --*) k="${1#--}"; k="${k//-/_}"; v[$k]="$2"; shift 2 ;;
    *) echo "unknown argument $1"; exit 1 ;;
  esac
done
files=("${src}/runs/registry.tsv")
[ -n "${LAB_SHARED:-}" ] && [ -d "${LAB_SHARED}" ] && { mkdir -p "${LAB_SHARED}/registry" 2>/dev/null && files+=("${LAB_SHARED}/registry/runs.tsv"); }
hdr=$(IFS=$'\t'; echo "${cols[*]}")
for f in "${files[@]}"; do [ -s "$f" ] || { mkdir -p "$(dirname "$f")"; echo "${hdr}" > "$f"; }; done
if [ "${update}" = "1" ]; then
  for f in "${files[@]}"; do
    if grep -q "^${v[run_id]}	" "$f"; then
      awk -F'\t' -v OFS='\t' -v id="${v[run_id]}" -v st="${v[status]}" -v geo="${v[geo_accession]:-}" '
        NR==1{for(i=1;i<=NF;i++)c[$i]=i} $1==id{$c["status"]=st; if(geo!="")$c["geo_accession"]=geo} {print}' "$f" > "$f.tmp" && mv "$f.tmp" "$f"
      echo "updated ${v[run_id]} -> ${v[status]} in $f"
    else echo "run ${v[run_id]} not in $f (add it first)"; fi
  done; exit 0
fi
if [ -t 0 ]; then
  for c in "${cols[@]}"; do read -r -p "${c} [${v[$c]:-}]: " x; [ -n "${x}" ] && v[$c]="${x}"; done
fi
[ -n "${v[run_id]:-}" ] || { echo "run_id is required (naming rule: <species>_<tissue>_<year>_<initials>)"; exit 1; }
echo "${v[run_id]}" | grep -qE '^[a-z0-9]+_[a-z0-9]+_[0-9]{4}_[a-z]{2,4}$' || echo "note: run_id does not follow <species>_<tissue>_<year>_<initials>"
row=""; for c in "${cols[@]}"; do row="${row}${row:+	}${v[$c]:-}"; done
for f in "${files[@]}"; do
  if grep -q "^${v[run_id]}	" "$f"; then echo "${v[run_id]} already in $f (use --status to update)"; else echo "${row}" >> "$f"; echo "added ${v[run_id]} to $f"; fi
done
