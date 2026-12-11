#!/bin/bash
# =============================================================================
# submit_bulk.sh - the bulk RNA-seq track in one command (B01 -> B02 -> B03 -> R steps).
#   B01 (index) --> B02 (fastp, array) --> B03 (salmon/STAR, array) --> run_bulk_steps --> report
#
# In plain words:
#   Starts the whole bulk RNA-seq chain with the right job order. Run it after
#   ./00_stage_check.sh bulk has passed. SKIP_REF=1 skips the index build.
#
# Usage, from scripts/ on a login node:   ./submit_bulk.sh
# =============================================================================
# preflight: builtin SKIP_REF SKIP_SLURM_ARGS
set -euo pipefail
cd "$(dirname "$0")"
export SLURM_SUBMIT_DIR="$PWD"
source ../config/config.sh
source ./wf_slurm.sh                 # part_for(): per-step partition from PART_* / SLURM_PARTITION
echo "sbatch options: ${SB_OPTS}"
mkdir -p ../logs
snap="${LOGS}/submitted_bulk_$(date +%Y%m%d_%H%M%S)"; mkdir -p "${snap}"
cp ../config/config.sh "${BULK_SAMPLES_TSV}" "${snap}/"
cp ../VERSION "${snap}/pipeline_version.txt" 2>/dev/null || true
( cd .. && git rev-parse HEAD 2>/dev/null || echo "not a git checkout" ) > "${snap}/pipeline_git_commit.txt"
# versions of the command-line tools on PATH right now (tools/check_software.sh; methods_text.R quotes them)
../tools/check_software.sh > "${snap}/software_versions.tsv" 2>/dev/null || true
mkdir -p "${ANALYSIS:-${WORK}/analysis}/provenance" && cp "${snap}/software_versions.tsv" "${ANALYSIS:-${WORK}/analysis}/provenance/" 2>/dev/null || true

n=$(($(grep -c . "${BULK_SAMPLES_TSV}") - 1)); echo "bulk samples: ${n}"
sdep=$(stage_dep bulk); [ -z "${sdep}" ] || echo "waiting for the stage-check checksum job (${sdep#afterok:})"
dep=$(dep_join "${sdep}")
if [ "${SKIP_REF:-0}" != "1" ]; then
  idx=$(sbatch --parsable ${SB_OPTS} "$(part_for 01)" ${dep} B01_build_bulk_index.sbatch); echo "B01 index:        job ${idx}"
  dep=$(dep_join "${sdep}" "afterok:${idx}")
else echo "B01 index:        skipped (SKIP_REF=1)"; fi
trim=$(sbatch --parsable ${SB_OPTS} "$(part_for BULK)" ${dep} --array=1-${n} B02_bulk_trim_qc.sbatch); echo "B02 fastp (array): job ${trim}"
quant=$(sbatch --parsable ${SB_OPTS} "$(part_for BULK)" --dependency=afterok:${trim} --array=1-${n} B03_bulk_quant.sbatch); echo "B03 quant (array): job ${quant}"
rs=$(sbatch --parsable ${SB_OPTS} "$(part_for BULK)" --dependency=afterok:${quant} run_bulk_steps.sbatch); echo "bulk R steps:      job ${rs}"
rep=$(sbatch --parsable ${SB_OPTS} "$(part_for R)" --dependency=afterok:${rs} render_report.sbatch); echo "run report:        job ${rep}"   # its bulk section reads B04/B06/B07
echo; echo "Chain submitted. Watch with: squeue -u \$USER. Results: ${BULK_OUT}"
