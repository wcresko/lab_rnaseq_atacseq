#!/bin/bash
# =============================================================================
# submit_atac.sh - one-command scATAC run with SLURM dependency chaining.
#   A01 (mkref) --> A02 (count, array) --> run_ATAC_steps (A03-A09)
#
# In plain words:
#   The one command that starts a whole scATAC run: reference, counting and the
#   ATAC R job, each waiting for the one before.
#
# Usage, from scripts/ on a login node:
#   ./submit_atac.sh              # full chain, including the ATAC reference
#   SKIP_REF=1 ./submit_atac.sh   # reference already built
#
# The RNA+ATAC join (join_rna_atac.sbatch) and the Multiome WNN step
# (join_multiome.sbatch) are submitted by hand. Snapshots config +
# samples_atac.tsv + pipeline VERSION into ${WORK}/logs/.
# =============================================================================
# preflight: builtin SKIP_REF SKIP_SLURM_ARGS
set -euo pipefail
cd "$(dirname "$0")"
export SLURM_SUBMIT_DIR="$PWD"
source ../config/config.sh
source ./wf_slurm.sh                 # part_for(): per-step partition from PART_* / SLURM_PARTITION
echo "sbatch options: ${SB_OPTS}"   # --account from PIRG, --mail-* when SLURM_MAIL is set
mkdir -p ../logs

snap="${LOGS}/submitted_atac_$(date +%Y%m%d_%H%M%S)"
mkdir -p "${snap}"
cp ../config/config.sh "${ATAC_SAMPLES_TSV}" "${snap}/"
cp ../VERSION "${snap}/pipeline_version.txt" 2>/dev/null || true
( cd .. && git rev-parse HEAD 2>/dev/null || echo "not a git checkout" ) > "${snap}/pipeline_git_commit.txt"
# versions of the command-line tools on PATH right now (tools/check_software.sh; methods_text.R quotes them)
../tools/check_software.sh > "${snap}/software_versions.tsv" 2>/dev/null || true
mkdir -p "${ANALYSIS:-${WORK}/analysis}/provenance" && cp "${snap}/software_versions.tsv" "${ANALYSIS:-${WORK}/analysis}/provenance/" 2>/dev/null || true
echo "config + ATAC samples snapshotted to ${snap} (pipeline $(cat ../VERSION 2>/dev/null))"

n_samples=$(($(grep -c . "${ATAC_SAMPLES_TSV}") - 1))
echo "samples in ${ATAC_SAMPLES_TSV}: ${n_samples}"

sdep=$(stage_dep atac); [ -z "${sdep}" ] || echo "waiting for the stage-check checksum job (${sdep#afterok:})"
dep=$(dep_join "${sdep}")
if [ "${SKIP_REF:-0}" != "1" ]; then
  ref=$(sbatch --parsable ${SB_OPTS} "$(part_for ATAC)" ${dep} A01_build_reference_atac.sbatch)
  echo "A01 mkref:          job ${ref}"
  dep=$(dep_join "${sdep}" "afterok:${ref}")
else
  echo "A01 mkref:          skipped (SKIP_REF=1)"
fi

count=$(sbatch --parsable ${SB_OPTS} "$(part_for ATAC)" ${dep} --array=1-${n_samples} A02_cellranger_atac_count.sbatch)
echo "A02 count (array):  job ${count}"

rsteps=$(sbatch --parsable ${SB_OPTS} "$(part_for ATAC)" --dependency=afterok:${count} run_ATAC_steps.sbatch)
echo "ATAC R steps A03-A09: job ${rsteps}"

echo
echo "Chain submitted. Watch with:  squeue -u \$USER"
echo "Optional, after both tracks finish:  sbatch join_rna_atac.sbatch"
echo "10x Multiome:                        sbatch join_multiome.sbatch"
