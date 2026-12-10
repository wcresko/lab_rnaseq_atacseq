#!/bin/bash
# wf_env.sh - sourced by the command-line (non-R) sbatch jobs: conda env or container.
#
# In plain words:
#   Every job needs its tools on PATH. Normally that means loading the conda
#   module and activating the env named in config.sh. When the matching
#   *_CONTAINER variable points at an Apptainer image that exists, the job
#   instead re-runs itself inside that image, where the same tools are already
#   on PATH; the run then records the image checksum as its environment. The
#   R jobs do the same thing in their own way (run_r in run_*_steps.sbatch).
#
# Usage (right after `source config.sh`, in place of the module/conda lines):
#   source "${SLURM_SUBMIT_DIR}/wf_env.sh"
#   use_env "${BULK_ENV}" "${BULK_CONTAINER:-}" B02_bulk_trim_qc.sbatch
# The third argument is this script's own file name in scripts/ (the job is
# re-executed from ${SLURM_SUBMIT_DIR}/<name> inside the container).
# preflight: builtin WF_IN_CONTAINER
use_env() {
  local env="$1" sif="${2:-}" self="${3:?script name}"
  if [ -n "${WF_IN_CONTAINER:-}" ]; then
    echo "==== inside container ${WF_IN_CONTAINER} ===="; return 0
  fi
  if [ -n "${sif}" ] && [ -s "${sif}" ]; then
    local binds="--bind ${WORK} --bind ${WF}"
    for d in /projects /scratch /gpfs; do [ -d "$d" ] && binds="${binds} --bind $d"; done
    echo "==== re-running ${self} inside ${sif} ===="
    exec apptainer exec ${binds} --env WF_IN_CONTAINER="${sif}" "${sif}" bash "${SLURM_SUBMIT_DIR}/${self}"
  fi
  module purge; module load "${CONDA_MODULE}"
  eval "$(conda shell.bash hook)" 2>/dev/null || true
  conda activate "${env}"
}
