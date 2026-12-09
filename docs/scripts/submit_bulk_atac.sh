#!/bin/bash
# =============================================================================
# submit_bulk_atac.sh - the bulk ATAC-seq track in one command (BA01 -> BA02 -> BA03 -> R steps).
#   BA01 (bowtie2 index) --> BA02 (align+filter, array) --> BA03 (peaks+counts) --> run_bulk_atac_steps
#
# In plain words:
#   Starts the whole bulk ATAC-seq chain with the right job order. Run it after
#   ./00_stage_check.sh bulk_atac has passed. SKIP_REF=1 skips the index build.
#
# Usage, from scripts/ on a login node:   ./submit_bulk_atac.sh
# =============================================================================
# preflight: builtin SKIP_REF SKIP_SLURM_ARGS
set -euo pipefail
cd "$(dirname "$0")"
export SLURM_SUBMIT_DIR="$PWD"
source ../config/config.sh
source ./wf_slurm.sh                 # part_for(): per-step partition from PART_* / SLURM_PARTITION
echo "sbatch options: ${SB_OPTS}"
mkdir -p ../logs
snap="${LOGS}/submitted_bulk_atac_$(date +%Y%m%d_%H%M%S)"; mkdir -p "${snap}"
cp ../config/config.sh "${BATAC_SAMPLES_TSV}" "${snap}/"
cp ../VERSION "${snap}/pipeline_version.txt" 2>/dev/null || true
( cd .. && git rev-parse HEAD 2>/dev/null || echo "not a git checkout" ) > "${snap}/pipeline_git_commit.txt"

n=$(($(grep -c . "${BATAC_SAMPLES_TSV}") - 1)); echo "bulk ATAC samples: ${n}"
dep=""
if [ "${SKIP_REF:-0}" != "1" ]; then
  idx=$(sbatch --parsable ${SB_OPTS} $(part_for ATAC) BA01_build_bowtie2_index.sbatch); echo "BA01 index:       job ${idx}"
  dep="--dependency=afterok:${idx}"
else echo "BA01 index:       skipped (SKIP_REF=1)"; fi
trim=$(sbatch --parsable ${SB_OPTS} $(part_for ATAC) ${dep} --array=1-${n} BA02_bulk_atac_align.sbatch); echo "BA02 align (array): job ${trim}"
quant=$(sbatch --parsable ${SB_OPTS} $(part_for ATAC) --dependency=afterok:${trim} BA03_bulk_atac_peaks.sbatch); echo "BA03 peaks+counts: job ${quant}"
rs=$(sbatch --parsable ${SB_OPTS} $(part_for ATAC) --dependency=afterok:${quant} run_bulk_atac_steps.sbatch); echo "bulk ATAC R steps: job ${rs}"
echo; echo "Chain submitted. Watch with: squeue -u \$USER. Results: ${BATAC_OUT}"
