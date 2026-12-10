#!/bin/bash
# tools/sweep.sh - run the R steps several times with different settings and
# compare the results, without touching the main run.
#
# In plain words:
#   "Would 20 PCs or resolution 0.8 change my clusters?" is answered by running
#   the same data through the R steps with the setting changed. This makes one
#   sub-run per setting under ${WORK}/sweeps/<tag>/, sharing the counts (a
#   symlink) and everything before the first affected step (checkpoints are
#   copied), submits run_R_steps.sbatch for each, and prints the command that
#   compares them when they finish.
#
# Usage, from scripts/ on a login node:
#   ../tools/sweep.sh <from_step> VAR=value [VAR=value ...]          one sub-run per argument
#   ../tools/sweep.sh 05 CLUSTER_RES=0.3 CLUSTER_RES=0.8 N_PCS=20     three sub-runs
#   ../tools/sweep.sh 05 "N_PCS=20,CLUSTER_RES=0.8"                   one sub-run, two settings
#   SWEEP_DRY=1 ../tools/sweep.sh ...                                 show without submitting
# <from_step> is the first step whose checkpoint must be recomputed (03..14).
# Compare afterwards:  Rscript ../tools/compare_runs.R ${WORK} ${WORK}/sweeps/<tag>
# preflight: builtin SWEEP_DRY
set -euo pipefail
cd "$(dirname "$0")/../scripts"; export SLURM_SUBMIT_DIR="$PWD"
source ../config/config.sh; source ./wf_slurm.sh
from="${1:?from_step (03..14)}"; shift; [ $# -ge 1 ] || { echo "give at least one VAR=value"; exit 1; }
for spec in "$@"; do
  tag=$(echo "${spec}" | tr ',=' '__' | tr -cd 'A-Za-z0-9_.-')
  sw="${WORK}/sweeps/${tag}"; mkdir -p "${sw}/analysis/data" "${sw}/analysis/output" "${sw}/logs" "${sw}/workflow/logs"   # workflow/logs: the sbatch --output path is ../logs from workflow/scripts
  [ -e "${sw}/counts" ] || ln -s "${COUNTS}" "${sw}/counts"
  # checkpoints before <from> are reused: copy (not link) so the sub-run is self-contained
  for ck in "${DATA}"/*; do b=$(basename "${ck}"); n="${b%%_*}"; [ "${n}" \< "${from}" ] && [ ! -e "${sw}/analysis/data/${b}" ] && cp -n "${ck}" "${sw}/analysis/data/" 2>/dev/null || true; done
  # a config that points WORK at the sub-run and applies the settings LAST (after the preset)
  { cat ../config/config.sh; echo; echo "# ---- sweep ${tag} ----"; echo "export WORK=${sw}"; echo "export ANALYSIS=${sw}/analysis; export DATA=${sw}/analysis/data; export OUT=${sw}/analysis/output; export LOGS=${sw}/logs; export COUNTS=${COUNTS}"
    echo "${spec}" | tr ',' '\n' | sed 's/^/export /'; } > "${sw}/workflow/config.sh"
  mkdir -p "${sw}/workflow/config" "${sw}/workflow/scripts"; cp "${sw}/workflow/config.sh" "${sw}/workflow/config/config.sh"
  cp -r ../config/presets "${sw}/workflow/config/" 2>/dev/null || true; cp "${SAMPLES_TSV}" "${sw}/workflow/config/" 2>/dev/null || true
  cp ./*.R ./*.sbatch ./*.sh "${sw}/workflow/scripts/"; cp ../VERSION "${sw}/workflow/" 2>/dev/null || true
  echo "== sweep ${tag}: from step ${from}, settings: ${spec}"
  echo "   ${sw}  (counts -> ${COUNTS}; checkpoints before ${from} copied)"
  if [ "${SWEEP_DRY:-0}" = "1" ]; then echo "   (dry run)"; continue; fi
  ( cd "${sw}/workflow/scripts" && export SLURM_SUBMIT_DIR="$PWD" && jid=$(sbatch --parsable ${SB_OPTS} "$(part_for R)" --job-name="sweep_${tag}" run_R_steps.sbatch) && echo "   submitted job ${jid}" )
done
echo; echo "When done:  Rscript ../tools/compare_runs.R ${WORK} ${WORK}/sweeps/<tag>   (config differences + headline numbers)"
echo "Sub-runs are disposable: rm -rf ${WORK}/sweeps/<tag> once the choice is made; record it in config.sh and the decision log (learn/decisions)."
