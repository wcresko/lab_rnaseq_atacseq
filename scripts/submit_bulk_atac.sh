#!/bin/bash
# =============================================================================
# submit_bulk_atac.sh - the bulk ATAC-seq track in one command (BA01 -> BA02 -> BA03 -> R steps).
#   BA01 (bowtie2 index) --> BA02 (align+filter, array) --> BA03 (peaks+counts) --> run_bulk_atac_steps --> report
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
# versions of the command-line tools on PATH right now (tools/check_software.sh; methods_text.R quotes them)
../tools/check_software.sh > "${snap}/software_versions.tsv" 2>/dev/null || true
mkdir -p "${ANALYSIS:-${WORK}/analysis}/provenance" && cp "${snap}/software_versions.tsv" "${ANALYSIS:-${WORK}/analysis}/provenance/" 2>/dev/null || true

n=$(($(grep -c . "${BATAC_SAMPLES_TSV}") - 1)); echo "bulk ATAC samples: ${n}"
# replicates per condition: peaks from one library per condition cannot be tested (BATAC_MIN_REPLICATES)
ccol=$(head -1 "${BATAC_SAMPLES_TSV}" | tr -d '\r' | tr '\t' '\n' | grep -nx "${DE_FACTOR:-condition}" | cut -d: -f1)
if [ -n "${ccol}" ]; then
  few=$(tail -n +2 "${BATAC_SAMPLES_TSV}" | tr -d '\r' | cut -f"${ccol}" | sort | uniq -c | awk -v m="${BATAC_MIN_REPLICATES:-2}" '$1<m{printf "%s(%s) ", $2, $1}')
  [ -z "${few}" ] || { echo "!! fewer than BATAC_MIN_REPLICATES=${BATAC_MIN_REPLICATES:-2} replicates for ${DE_FACTOR:-condition} level(s): ${few}- add replicates or set BATAC_MIN_REPLICATES=1 to proceed without a test"; exit 1; }
fi
sdep=$(stage_dep bulk_atac); [ -z "${sdep}" ] || echo "waiting for the stage-check checksum job (${sdep#afterok:})"
dep=$(dep_join "${sdep}")
if [ "${SKIP_REF:-0}" != "1" ]; then
  idx=$(sbatch --parsable ${SB_OPTS} "$(part_for ATAC)" ${dep} BA01_build_bowtie2_index.sbatch); echo "BA01 index:       job ${idx}"
  dep=$(dep_join "${sdep}" "afterok:${idx}")
else echo "BA01 index:       skipped (SKIP_REF=1)"; fi
trim=$(sbatch --parsable ${SB_OPTS} "$(part_for ATAC)" ${dep} --array=1-${n} BA02_bulk_atac_align.sbatch); echo "BA02 align (array): job ${trim}"
quant=$(sbatch --parsable ${SB_OPTS} "$(part_for ATAC)" --dependency=afterok:${trim} BA03_bulk_atac_peaks.sbatch); echo "BA03 peaks+counts: job ${quant}"
rs=$(sbatch --parsable ${SB_OPTS} "$(part_for ATAC)" --dependency=afterok:${quant} run_bulk_atac_steps.sbatch); echo "bulk ATAC R steps: job ${rs}"
rep=$(sbatch --parsable ${SB_OPTS} "$(part_for R)" --dependency=afterok:${rs} render_report.sbatch); echo "run report:        job ${rep}"   # its bulk section reads BA04/BA06
echo; echo "Chain submitted. Watch with: squeue -u \$USER. Results: ${BATAC_OUT}"
