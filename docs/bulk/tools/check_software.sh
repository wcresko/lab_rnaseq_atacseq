#!/usr/bin/env bash
# tools/check_software.sh  -  which version of every command-line tool is actually on PATH
# -----------------------------------------------------------------------------
# In plain words: the pipeline calls programs that live outside R (Cell Ranger,
# STAR, salmon, bowtie2, MACS3, ...). This prints one line per tool with the
# version found right now, so a run's provenance says exactly what was used and
# the methods section can quote it. Launchers (submit_*.sh) run it into the
# provenance snapshot; tools/methods_text.R reads that table.
#
# Usage:
#   tools/check_software.sh                 # tool <TAB> version <TAB> path, for config/software_inventory.tsv
#   tools/check_software.sh --latest        # also the newest release on GitHub (needs network), for the
#                                           # monthly version-watch Action (.github/workflows/version_watch.yml)
#   tools/check_software.sh STAR salmon     # only these
# Load the environment first (conda activate / module load) so the right copy is on PATH;
# a tool that is not found prints "not found" rather than failing the run.
# -----------------------------------------------------------------------------
set -uo pipefail
here="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
inv="${here}/config/software_inventory.tsv"
latest=0; only=()
for a in "$@"; do case "$a" in --latest) latest=1 ;; *) only+=("$a") ;; esac; done

ver_of() {   # best-effort version string for one command
  local c="$1" out=""
  command -v "$c" >/dev/null 2>&1 || { echo "not found"; return; }
  case "$c" in
    cellranger|cellranger-atac) out=$("$c" --version 2>&1 | head -1) ;;
    STAR) out=$(STAR --version 2>&1 | head -1) ;;
    salmon) out=$(salmon --version 2>&1 | head -1) ;;
    bowtie2) out=$(bowtie2 --version 2>&1 | head -1) ;;
    samtools) out=$(samtools --version 2>&1 | head -1) ;;
    picard) out=$(picard MarkDuplicates --version 2>&1 | grep -m1 -o 'Version:.*' ) ;;
    macs3) out=$(macs3 --version 2>&1 | head -1) ;;
    Genrich) out=$(Genrich --version 2>&1 | head -1) ;;
    bedtools) out=$(bedtools --version 2>&1 | head -1) ;;
    featureCounts) out=$(featureCounts -v 2>&1 | grep -m1 -i 'featureCounts') ;;
    velocyto) out=$(velocyto --version 2>&1 | head -1) ;;
    emapper.py) out=$(emapper.py --version 2>&1 | grep -m1 -o 'emapper-[0-9.]*') ;;
    multiqc) out=$(multiqc --version 2>&1 | head -1) ;;
    apptainer) out=$(apptainer --version 2>&1 | head -1) ;;
    R) out=$(R --version 2>&1 | head -1) ;;
    python) out=$(python --version 2>&1 | head -1) ;;
    quarto) out=$(quarto --version 2>&1 | head -1) ;;
    fastp) out=$(fastp --version 2>&1 | head -1) ;;
    *) out=$("$c" --version 2>&1 | head -1) ;;
  esac
  out=$(echo "$out" | grep -oE '[0-9]+\.[0-9]+(\.[0-9]+)?([a-z0-9._-]*)?' | head -1)
  echo "${out:-unknown}"
}

latest_of() {   # newest GitHub release tag for a source URL (empty when not GitHub / offline)
  local url="$1" repo
  repo=$(echo "$url" | sed -n 's#https://github.com/\([^/]*/[^/]*\).*#\1#p'); [ -n "$repo" ] || { echo ""; return; }
  curl -fsSL --max-time 15 "https://api.github.com/repos/${repo}/releases/latest" 2>/dev/null \
    | grep -m1 '"tag_name"' | sed 's/.*"tag_name": *"\([^"]*\)".*/\1/' | sed 's/^[vV]//'
}

if [ "$latest" = 1 ]; then printf "tool\tfound\tpinned\tlatest_release\n"; else printf "tool\tversion\tpath\n"; fi
# shellcheck disable=SC2034   # where/used are columns we do not print
tail -n +2 "$inv" | tr -d '\r' | while IFS=$'\t' read -r tool cmd pin where used src; do
  [ -n "$tool" ] || continue
  if [ ${#only[@]} -gt 0 ]; then printf '%s\n' "${only[@]}" | grep -qx "$tool" || continue; fi
  v=$(ver_of "$cmd")
  if [ "$latest" = 1 ]; then
    l=$(latest_of "$src"); printf "%s\t%s\t%s\t%s\n" "$tool" "$v" "$pin" "${l:-?}"
  else
    printf "%s\t%s\t%s\n" "$tool" "$v" "$(command -v "$cmd" 2>/dev/null || echo -)"
  fi
done
