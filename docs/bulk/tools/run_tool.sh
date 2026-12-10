#!/bin/bash
# tools/run_tool.sh - run any helper script as a SLURM job instead of on the login node
#
# In plain words:
#   Talapas login nodes are shared and small; anything that takes more than a
#   few minutes or more than a few GB (building containers, fetching test data,
#   md5 of a delivery, a big R script) belongs in a job. This wraps the command
#   in `sbatch --wrap` on the PART_TOOLS partition with the lab's account and
#   mail options, so the helper scripts need no sbatch header of their own.
#
# Usage, from the repo root or scripts/:
#   tools/run_tool.sh containers/build_containers.sh
#   tools/run_tool.sh validate/fetch_test_data.sh /scratch/nereus/$USER/test_data all
#   tools/run_tool.sh --cpus 8 --mem 64G --time 12:00:00 tools/make_ortholog_table.R genespace ...
#   tools/run_tool.sh --env r Rscript tools/compare_runs.R runA runB     (activates R_ENV first)
# Options before the command: --cpus N --mem SIZE --time HH:MM:SS --env r|py|atac|bulk --name JOB
# Output goes to ${LOGS}/tool_<name>_<jobid>.out. Default: 4 cpus, 16G, 4 h.
# preflight: builtin WF_TOOL_ENV
set -euo pipefail
here=$(cd "$(dirname "$0")/.." && pwd); export SLURM_SUBMIT_DIR="${here}/scripts"
source "${here}/config/config.sh"
cpus=4; mem=16G; time=04:00:00; env=""; name=""
while [ $# -gt 0 ]; do case "$1" in
  --cpus) cpus="$2"; shift 2 ;; --mem) mem="$2"; shift 2 ;; --time) time="$2"; shift 2 ;;
  --env) env="$2"; shift 2 ;; --name) name="$2"; shift 2 ;; -h|--help) sed -n 2,18p "$0"; exit 0 ;;
  *) break ;; esac; done
[ $# -gt 0 ] || { sed -n 2,18p "$0"; exit 1; }
cmd="$1"; shift
case "${cmd}" in /*) ;; *) [ -e "${here}/${cmd}" ] && cmd="${here}/${cmd}" ;; esac
[ -n "${name}" ] || name=$(basename "${cmd}" | sed 's/\.[^.]*$//')
pre="cd ${here}/scripts; source ../config/config.sh;"
if [ -n "${env}" ]; then
  v=$(echo "${env}" | tr a-z A-Z)_ENV; [ "${env}" = py ] && v=PY_ENV
  pre="${pre} module load ${CONDA_MODULE}; eval \"\$(conda shell.bash hook)\"; conda activate ${!v};"
fi
run="${cmd}"; case "${cmd}" in *.sh) run="bash ${cmd}" ;; *.R) run="Rscript ${cmd}" ;; *.py) run="python ${cmd}" ;; esac
mkdir -p "${LOGS}"
jid=$(sbatch --parsable ${SB_OPTS} --partition="${PART_TOOLS:-${SLURM_PARTITION:-compute}}" --job-name="tool_${name}" \
      --cpus-per-task="${cpus}" --mem="${mem}" --time="${time}" --output="${LOGS}/tool_${name}_%j.out" \
      --wrap="${pre} ${run} $*")
echo "job ${jid}: ${run} $* (log ${LOGS}/tool_${name}_${jid}.out)"
