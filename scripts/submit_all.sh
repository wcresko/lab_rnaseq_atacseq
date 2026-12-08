#!/bin/bash
# =============================================================================
# submit_all.sh — one-command run with SLURM dependency chaining.
#
#   01 (mkref) ──► 02 (count, array) ──┬──► run_R_steps ──┐
#                                        └──► 11 (velocyto)┴──► 12 (scVelo)
#                                                                 └──► report
#
# Usage, from scripts/ on a login node:
#   ./submit_all.sh              # full chain, including mkref
#   SKIP_REF=1 ./submit_all.sh   # reference already built (reruns, 2nd species pass)
#
# Also snapshots config + samples.tsv into ${WORK}/logs/ (provenance).
# =============================================================================
set -euo pipefail
cd "$(dirname "$0")"
export SLURM_SUBMIT_DIR="$PWD"      # so config sourcing works outside sbatch
source ../config/config.sh
mkdir -p ../logs                    # #SBATCH --output=../logs/... needs it to exist

# provenance snapshot of exactly what was submitted
snap="${LOGS}/submitted_$(date +%Y%m%d_%H%M%S)"
mkdir -p "${snap}"
cp ../config/config.sh "${SAMPLES_TSV}" "${snap}/"
echo "config + samples snapshotted to ${snap}"

n_samples=$(($(grep -c . "${SAMPLES_TSV}") - 1))
echo "samples in ${SAMPLES_TSV}: ${n_samples}"

dep=""
if [ "${SKIP_REF:-0}" != "1" ]; then
  ref=$(sbatch --parsable 01_build_reference.sbatch)
  echo "01 mkref:          job ${ref}"
  dep="--dependency=afterok:${ref}"
else
  echo "01 mkref:          skipped (SKIP_REF=1)"
fi

count=$(sbatch --parsable ${dep} --array=1-${n_samples} 02_cellranger_count.sbatch)
echo "02 count (array):  job ${count}"

rsteps=$(sbatch --parsable --dependency=afterok:${count} run_R_steps.sbatch)
echo "R steps 03-10(+14): job ${rsteps}"

velo=$(sbatch --parsable --dependency=afterok:${count} --array=1-${n_samples} 11_velocyto.sbatch)
echo "11 velocyto:       job ${velo}"

scv=$(sbatch --parsable --dependency=afterok:${rsteps}:${velo} 12_velocity.sbatch)
echo "12 scVelo:         job ${scv}"

rep=$(sbatch --parsable --dependency=afterok:${scv} render_report.sbatch)
echo "run report:         job ${rep}"

echo
echo "Chain submitted. Watch with:  squeue -u \$USER"
echo "A failed job cancels its dependents (DependencyNeverSatisfied) —"
echo "fix, then resubmit from the failed stage (checkpoints skip finished work)."
