#!/bin/bash
# =============================================================================
# submit_all.sh - one-command run with SLURM dependency chaining.
#   01 (mkref) --> 02 (count, array) --+--> run_R_steps --+
#                                      +--> 11 (velocyto)-+--> 12 (scVelo)
#                                                              +--> [15 LIANA if LIANA=1]
#                                                              +--> report
#
# In plain words:
#   The one command that starts a whole run. It submits every job and tells
#   SLURM the order, so later jobs wait for earlier ones, and it saves a copy of
#   the settings used.
#
# Usage, from scripts/ on a login node:
#   ./submit_all.sh              # full chain, including mkref
#   SKIP_REF=1 ./submit_all.sh   # reference already built (reruns, 2nd species pass)
#
# Also snapshots config + samples.tsv + pipeline VERSION into ${WORK}/logs/.
# =============================================================================
set -euo pipefail
cd "$(dirname "$0")"
export SLURM_SUBMIT_DIR="$PWD"      # so config sourcing works outside sbatch
source ../config/config.sh
echo "sbatch options: ${SB_OPTS}"   # --account from PIRG, --mail-* when SLURM_MAIL is set
mkdir -p ../logs                    # #SBATCH --output=../logs/... needs it to exist

# provenance snapshot of exactly what was submitted
snap="${LOGS}/submitted_$(date +%Y%m%d_%H%M%S)"
mkdir -p "${snap}"
cp ../config/config.sh "${SAMPLES_TSV}" "${snap}/"
cp ../VERSION "${snap}/pipeline_version.txt" 2>/dev/null || true
( cd .. && git rev-parse HEAD 2>/dev/null || echo "not a git checkout" ) > "${snap}/pipeline_git_commit.txt"
echo "config + samples snapshotted to ${snap} (pipeline $(cat ../VERSION 2>/dev/null))"

n_samples=$(($(grep -c . "${SAMPLES_TSV}") - 1))
echo "samples in ${SAMPLES_TSV}: ${n_samples}"
if [ "${n_samples}" -lt 2 ]; then
  echo "WARNING: fewer than 2 samples; pseudobulk DE (07) and differential abundance (08) will be skipped"
fi

dep=""
if [ "${SKIP_REF:-0}" != "1" ]; then
  ref=$(sbatch --parsable ${SB_OPTS} 01_build_reference.sbatch)
  echo "01 mkref:          job ${ref}"
  dep="--dependency=afterok:${ref}"
else
  echo "01 mkref:          skipped (SKIP_REF=1)"
fi

count=$(sbatch --parsable ${SB_OPTS} ${dep} --array=1-${n_samples} 02_cellranger_count.sbatch)
echo "02 count (array):  job ${count}"

rsteps=$(sbatch --parsable ${SB_OPTS} --dependency=afterok:${count} run_R_steps.sbatch)
echo "R steps 03-10(+14): job ${rsteps}"

velo=$(sbatch --parsable ${SB_OPTS} --dependency=afterok:${count} --array=1-${n_samples} 11_velocyto.sbatch)
echo "11 velocyto:       job ${velo}"

scv=$(sbatch --parsable ${SB_OPTS} --dependency=afterok:${rsteps}:${velo} 12_velocity.sbatch)
echo "12 scVelo:         job ${scv}"

report_dep="${scv}"
if [ "${LIANA:-0}" = "1" ]; then
  li=$(sbatch --parsable ${SB_OPTS} --dependency=afterok:${rsteps} 15_cell_communication.sbatch)
  echo "15 LIANA:          job ${li}"
  report_dep="${scv}:${li}"
fi

rep=$(sbatch --parsable ${SB_OPTS} --dependency=afterok:${report_dep} render_report.sbatch)
echo "run report:         job ${rep}"

echo
echo "Chain submitted. Watch with:  squeue -u \$USER"
echo "A failed job cancels its dependents (DependencyNeverSatisfied) -"
echo "fix, then resubmit from the failed stage (checkpoints skip finished work)."
