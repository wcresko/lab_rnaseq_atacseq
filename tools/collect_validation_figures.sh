#!/bin/bash
# =============================================================================
# tools/collect_validation_figures.sh - put the validation runs' figures on the step pages (item 11).
#
# In plain words:
#   After an accepted validation run (learn/validated_runs), copy the figures
#   that config/validation_figures.tsv lists from that run's output folders
#   into images/validation/. A step page that calls {{< valfig <file> >}}
#   shows the figure from then on (tools/valfig.lua); until the file exists
#   the call shows nothing. Commit images/validation/ with the run's entry in
#   learn/validated_runs.qmd.
#
# Usage, from the repository root (on Talapas, or wherever the run folder is):
#   bash tools/collect_validation_figures.sh <WORK> [sc|atac|bulk|bulk_atac]
#   <WORK> is the run folder (the WORK of config_test.sh); the track limits the copy.
# =============================================================================
set -euo pipefail
cd "$(dirname "$0")/.."
work="${1:?usage: collect_validation_figures.sh <WORK> [track]}"; only="${2:-}"
mkdir -p images/validation
declare -A base=( [sc]="${work}/analysis/output" [atac]="${work}/analysis/atac/output"
                  [bulk]="${work}/analysis/bulk/output" [bulk_atac]="${work}/analysis/bulk_atac/output" )
n=0
while IFS=$'\t' read -r track src file _caption; do
  case "${track}" in ''|'#'*|track) continue ;; esac
  [ -z "${only}" ] || [ "${only}" = "${track}" ] || continue
  # shellcheck disable=SC2086
  hit=$(ls -1 ${base[$track]}/${src} 2>/dev/null | head -1 || true)
  if [ -n "${hit}" ]; then cp "${hit}" "images/validation/${file}"; echo "  ok    ${file}  <- ${hit#"${work}"/}"; n=$((n + 1))
  else echo "  --    ${file}: no ${src} under ${base[$track]#"${work}"/}"; fi
done < config/validation_figures.tsv
echo "copied ${n} figures into images/validation/; render (bash tools/render_all.sh) to see them on the step pages"
