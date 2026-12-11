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
# preflight: builtin SKIP_REF SKIP_SLURM_ARGS STAGE_MD5_HERE STAGE_NO_SUBMIT WF_NO_SEURAT ENSEMBL_MIRROR CORE_ANCHORS
set -euo pipefail
cd "$(dirname "$0")"
export SLURM_SUBMIT_DIR="$PWD"      # so config sourcing works outside sbatch
source ../config/config.sh
source ./wf_slurm.sh                 # part_for(): per-step partition from PART_* / SLURM_PARTITION
echo "sbatch options: ${SB_OPTS}"   # --account from PIRG, --mail-* when SLURM_MAIL is set
mkdir -p ../logs                    # #SBATCH --output=../logs/... needs it to exist

# provenance snapshot of exactly what was submitted
snap="${LOGS}/submitted_$(date +%Y%m%d_%H%M%S)"
mkdir -p "${snap}"
cp ../config/config.sh "${SAMPLES_TSV}" "${snap}/"
cp ../VERSION "${snap}/pipeline_version.txt" 2>/dev/null || true
( cd .. && git rev-parse HEAD 2>/dev/null || echo "not a git checkout" ) > "${snap}/pipeline_git_commit.txt"
# versions of the command-line tools on PATH right now (tools/check_software.sh; methods_text.R quotes them)
../tools/check_software.sh > "${snap}/software_versions.tsv" 2>/dev/null || true
mkdir -p "${ANALYSIS:-${WORK}/analysis}/provenance" && cp "${snap}/software_versions.tsv" "${ANALYSIS:-${WORK}/analysis}/provenance/" 2>/dev/null || true
echo "config + samples snapshotted to ${snap} (pipeline $(cat ../VERSION 2>/dev/null))"

n_samples=$(($(grep -c . "${SAMPLES_TSV}") - 1))
echo "samples in ${SAMPLES_TSV}: ${n_samples}"
if [ "${n_samples}" -lt 2 ]; then
  echo "WARNING: fewer than 2 samples; pseudobulk DE (07) and differential abundance (08) will be skipped"
fi

# COUNTER=cellranger (01/02) or starsolo (01b/02b): same outputs layout downstream
if [ "${COUNTER:-cellranger}" = "starsolo" ]; then ref_job=01b_starsolo_index.sbatch; count_job=02b_starsolo_count.sbatch
else ref_job=01_build_reference.sbatch; count_job=02_cellranger_count.sbatch; fi
echo "counter: ${COUNTER:-cellranger} (${count_job})"

if [ "${CONTAM_SCREEN:-0}" = "1" ]; then
  cs=$(sbatch --parsable ${SB_OPTS} "$(part_for 02)" --array=1-${n_samples} ../tools/contamination_screen.sbatch)
  echo "contamination screen (array): job ${cs}  (independent of the chain; see ${OUT}/contamination/)"
fi

sdep=$(stage_dep rna); [ -z "${sdep}" ] || echo "waiting for the stage-check checksum job (${sdep#afterok:})"
dep=$(dep_join "${sdep}")
if [ "${SKIP_REF:-0}" != "1" ]; then
  ref=$(sbatch --parsable ${SB_OPTS} "$(part_for 01)" ${dep} ${ref_job})
  echo "01 reference:      job ${ref}"
  dep=$(dep_join "${sdep}" "afterok:${ref}")
else
  echo "01 reference:      skipped (SKIP_REF=1)"
fi

if [ "${MULTIPLEX:-none}" != "none" ]; then
  # tagged samples share a GEM well: one cellranger multi run per well (02m), samples laid out as 02 would
  fq_col=$(head -1 "${SAMPLES_TSV}" | tr -d '\r' | tr '\t' '\n' | grep -nx fastq_sample | cut -d: -f1)
  n_wells=$(tail -n +2 "${SAMPLES_TSV}" | tr -d '\r' | cut -f"${fq_col}" | awk 'NF' | sort -u | wc -l)
  count=$(sbatch --parsable ${SB_OPTS} "$(part_for 02)" ${dep} --array=1-${n_wells} 02m_cellranger_multi.sbatch)
  echo "02m multi (${MULTIPLEX}, ${n_wells} wells): job ${count}"
else
  count=$(sbatch --parsable ${SB_OPTS} "$(part_for 02)" ${dep} --array=1-${n_samples} ${count_job})
  echo "02 count (array):  job ${count}"
fi

r_dep="${count}"
if [ "${AMBIENT:-none}" = "cellbender" ]; then
  cb=$(sbatch --parsable ${SB_OPTS} "$(part_for GPU)" --gres=gpu:1 --dependency=afterok:${count} --array=1-${n_samples} 03a_cellbender.sbatch)
  echo "03a CellBender (GPU array): job ${cb}"; r_dep="${cb}"
fi
rsteps=$(sbatch --parsable ${SB_OPTS} "$(part_for R)" --dependency=afterok:${r_dep} run_R_steps.sbatch)
echo "R steps 03-10(+14): job ${rsteps}"

velo=$(sbatch --parsable ${SB_OPTS} "$(part_for 11)" --dependency=afterok:${count} --array=1-${n_samples} 11_velocyto.sbatch)
echo "11 velocyto:       job ${velo}"

scv=$(sbatch --parsable ${SB_OPTS} "$(part_for R)" --dependency=afterok:${rsteps}:${velo} 12_velocity.sbatch)
echo "12 scVelo:         job ${scv}"

report_dep="${scv}"
if [ "${GRN_METHOD:-none}" != "none" ]; then
  grn=$(sbatch --parsable ${SB_OPTS} "$(part_for R)" --dependency=afterok:${rsteps} 18_grn.sbatch)
  echo "18 GRN (${GRN_METHOD}): job ${grn}"; report_dep="${report_dep}:${grn}"
fi
if [ "${LIANA:-0}" = "1" ]; then
  li=$(sbatch --parsable ${SB_OPTS} "$(part_for R)" --dependency=afterok:${rsteps} 15_cell_communication.sbatch)
  echo "15 LIANA:          job ${li}"
  report_dep="${report_dep}:${li}"   # keep the GRN job (18) in the list when both are on
fi

rep=$(sbatch --parsable ${SB_OPTS} "$(part_for R)" --dependency=afterok:${report_dep} render_report.sbatch)
echo "run report:         job ${rep}"

echo
echo "Chain submitted. Watch with:  squeue -u \$USER"
echo "A failed job cancels its dependents (DependencyNeverSatisfied) -"
echo "fix, then resubmit from the failed stage (checkpoints skip finished work)."
