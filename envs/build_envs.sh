#!/bin/bash
# envs/build_envs.sh - build the workflow's conda environments with one command
#
# In plain words:
#   Each track needs its own set of programs. This script creates them from the
#   yml files here, either in your own conda area (default) or in the lab's
#   shared area on /projects so everyone uses the same copy (--shared). It uses
#   mamba when it is installed (much faster) and conda otherwise, and prints the
#   lines to put in config.sh afterwards.
#
# Usage, on a Talapas login node (or inside `salloc` when a build is slow):
#   envs/build_envs.sh r                     # one env:  r | py | atac | bulk | eggnog | samap | cellbender | grn
#   envs/build_envs.sh all                   # every env (cellbender and grn only with --with-optional)
#   envs/build_envs.sh all --shared          # into ${LAB_SHARED}/envs/<name> for the whole lab
#   envs/build_envs.sh r --prefix /path/dir  # into /path/dir/<name>
#   envs/build_envs.sh r --lock              # from the explicit lock file instead of the yml (exact rebuild)
# After a shared build: set ENV_PREFIX_DIR=${LAB_SHARED}/envs in config.sh, and
# `conda config --add envs_dirs ${LAB_SHARED}/envs` so `conda env list` shows them.
# Shared area rules (handbook skills/environments#shared): umask 002 and setgid so the group can update them;
# CONDA_PKGS_DIRS on /projects (not $HOME, which is small) while building.
set -euo pipefail
cd "$(dirname "$0")"
src=$(cd .. && pwd); export SLURM_SUBMIT_DIR="${src}/scripts"
source "${src}/config/config.sh" 2>/dev/null || true
what="${1:-}"; prefix=""; shared=0; use_lock=0; optional=0
shift || true
for a in "$@"; do case "$a" in
  --shared) shared=1 ;; --prefix) : ;; --lock) use_lock=1 ;; --with-optional) optional=1 ;;
  *) [ -z "${prefix}" ] && [ "${prev:-}" = "--prefix" ] && prefix="$a" ;; esac; prev="$a"; done
[ -n "${what}" ] || { sed -n 2,20p "$0"; exit 1; }
module load "${CONDA_MODULE:-miniconda3/20260319}" 2>/dev/null || true
eval "$(conda shell.bash hook)" 2>/dev/null || true
solver=conda; command -v mamba >/dev/null 2>&1 && solver=mamba
if [ "${shared}" = 1 ]; then prefix="${LAB_SHARED:-/projects/${PIRG:-nereus}/shared}/envs"; umask 002; fi
[ -z "${prefix}" ] || { mkdir -p "${prefix}"; [ "${shared}" = 1 ] && chmod g+ws "${prefix}" 2>/dev/null || true; }
export CONDA_PKGS_DIRS="${CONDA_PKGS_DIRS:-/projects/${PIRG:-nereus}/${USER}/conda_pkgs}"; mkdir -p "${CONDA_PKGS_DIRS}"

declare -A yml=([r]=environment_r.yml [py]=environment_python.yml [atac]=environment_atac.yml [bulk]=environment_bulk.yml
                [eggnog]=environment_eggnog.yml [samap]=environment_samap.yml [cellbender]=environment_cellbender.yml [grn]=environment_grn.yml)
list="${what}"
if [ "${what}" = all ]; then list="r py atac bulk eggnog samap"; [ "${optional}" = 1 ] && list="${list} cellbender grn"; fi
for e in ${list}; do
  f="${yml[$e]:-}"; [ -n "${f}" ] || { echo "unknown env '${e}' (r|py|atac|bulk|eggnog|samap|cellbender|grn|all)"; exit 1; }
  name=$(grep -m1 '^name:' "${f}" | awk '{print $2}')
  target=(--name "${name}"); [ -z "${prefix}" ] || target=(--prefix "${prefix}/${name}")
  if { [ -z "${prefix}" ] && conda env list | awk '{print $1}' | grep -qx "${name}"; } || { [ -n "${prefix}" ] && [ -d "${prefix}/${name}" ]; }; then
    echo "== ${e}: ${name} exists (remove it first to rebuild) =="; continue; fi
  echo "== building ${e} from ${f} (${solver}) =="
  if [ "${use_lock}" = 1 ] && [ -s "${f%.yml}.lock.txt" ]; then
    ${solver} create -y "${target[@]}" --file "${f%.yml}.lock.txt"
  else
    ${solver} env create -y "${target[@]}" -f "${f}"
  fi
  # the GitHub R packages the yml header lists (sceasy, presto, hdWGCNA, ...): run its Rscript lines
  if [ "${e}" = r ]; then
    conda activate "${prefix:+${prefix}/}${name}"
    grep -E '^#   Rscript -e' "${f}" | sed 's/^#   //' | while read -r cmd; do echo "   ${cmd}"; eval "${cmd}" || echo "   (failed: ${cmd})"; done
    conda deactivate
  fi
  [ "${shared}" = 1 ] && chmod -R g+rwX "${prefix}/${name}" 2>/dev/null || true
  echo "== ${e} done: ${prefix:+${prefix}/}${name}"
done
echo
echo "config.sh lines to check:"
for e in ${list}; do name=$(grep -m1 '^name:' "${yml[$e]}" | awk '{print $2}'); v=$(echo "${e}" | tr a-z A-Z)_ENV; [ "${e}" = py ] && v=PY_ENV; echo "  export ${v}=${name}"; done
[ -z "${prefix}" ] || echo "  export ENV_PREFIX_DIR=${prefix}      # envs live here, not in ~/.conda"
echo "Then: envs/make_lockfiles.sh (records exact builds) and scripts/preflight.sh"
