#!/bin/bash
#SBATCH --account=nereus
# (fallback account; submit scripts pass --account=${PIRG} from config.sh, which overrides it)
#SBATCH --partition=compute
#SBATCH --job-name=scatac_R_steps
#SBATCH --output=../logs/%x_%j.out
#SBATCH --error=../logs/%x_%j.err
#SBATCH --time=24:00:00
#SBATCH --nodes=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=128G
# -----------------------------------------------------------------------------
# The scATAC R series, run in order inside one job, each step checkpointed
# to ${ATAC_DATA} (skipped if its checkpoint exists - delete a checkpoint and
# everything after it to redo):
#   A03_atac_qc_merge.R          <- workshop Module 16 (Signac QC, merge)
#   A04_atac_doublets.R          <- lab addition (scDblFinder and/or AMULET)
#   A05_atac_integrate_cluster.R <- Module 16 (TF-IDF, LSI, Harmony, clusters;
#                                   ATAC_PEAKS=macs3 re-calls peaks per cluster)
#   A06_atac_gene_activity.R     <- Module 16 (gene activity, markers, labels)
#   A07_atac_pseudobulk_da.R     <- Module 06 pattern on peaks (DESeq2, contrasts)
#   A08_atac_motifs.R            <- Module 16 (JASPAR or CIS-BP motifs, chromVAR)
#   A09_links_footprints.R       <- ATAC_LINKS=1: peak-gene links, TF footprints
#
# In plain words:
#   The ATAC counterpart of run_R_steps.sbatch: one job that runs A03 to A09 in
#   order with checkpoints, in the ATAC environment.
#
# The R steps reuse wf_common.R unchanged: this script points DATA, OUT and
# SAMPLES_TSV at the ATAC locations before running them.
# ATAC_CONTAINER (config.sh): run every Rscript inside an Apptainer image.
#
# Submit FROM scripts/ AFTER A02 completes:  sbatch run_ATAC_steps.sbatch
# -----------------------------------------------------------------------------
set -euo pipefail
source "${SLURM_SUBMIT_DIR}/../config/config.sh"

module purge
module load "${CONDA_MODULE}"
eval "$(conda shell.bash hook)" 2>/dev/null || true
if [ -n "${ATAC_CONTAINER:-}" ] && [ -s "${ATAC_CONTAINER}" ]; then
  echo "==== running ATAC steps inside ${ATAC_CONTAINER} ===="
  run_r() { apptainer exec --bind "${WORK}" --bind "${WF}" "${ATAC_CONTAINER}" Rscript "$@"; }
else
  conda activate "${ATAC_ENV}"
  run_r() { Rscript "$@"; }
fi
export R_LIBS_USER=""

# ATAC locations for the shared helpers in wf_common.R
export DATA="${ATAC_DATA}" OUT="${ATAC_OUT}" SAMPLES_TSV="${ATAC_SAMPLES_TSV}" COUNTS="${COUNTS_ATAC}"

[ "${TEST_MODE:-0}" = "1" ] && echo "#### TEST_MODE=1: subsampling to ${TEST_CELLS} cells/sample - wiring check, not science ####"

cd "${SLURM_SUBMIT_DIR}"

declare -A checkpoint=(
  [A03_atac_qc_merge.R]="${ATAC_DATA}/A03_merged_qc.rds"
  [A04_atac_doublets.R]="${ATAC_DATA}/A04_dedoub.rds"
  [A05_atac_integrate_cluster.R]="${ATAC_DATA}/A05_integrated.rds"
  [A06_atac_gene_activity.R]="${ATAC_DATA}/A06_annotated.rds"
  [A07_atac_pseudobulk_da.R]="${ATAC_DATA}/A07_da.rds"
  [A08_atac_motifs.R]="${ATAC_DATA}/A08_motifs.rds"
  [A09_links_footprints.R]="${ATAC_DATA}/A09_links.rds"
)
steps=(A03_atac_qc_merge.R A04_atac_doublets.R A05_atac_integrate_cluster.R
       A06_atac_gene_activity.R A07_atac_pseudobulk_da.R A08_atac_motifs.R)
[ "${ATAC_LINKS:-1}" = "1" ] && steps+=(A09_links_footprints.R)

for step in "${steps[@]}"; do
  if [ -e "${checkpoint[$step]}" ]; then
    echo "==== SKIP ${step} (checkpoint exists: ${checkpoint[$step]}) ===="
    continue
  fi
  echo "==== RUNNING ${step} ===="
  run_r "${step}"
  echo "==== FINISHED ${step} ===="
done

# ---- provenance -----------------------------------------------------------------
prov="${ANALYSIS}/atac/provenance"; mkdir -p "${prov}"
cp "${SLURM_SUBMIT_DIR}/../config/config.sh" "${prov}/config_used.sh"
cp "${ATAC_SAMPLES_TSV}" "${prov}/samples_used.tsv"
cp "${WF}/VERSION" "${prov}/pipeline_version.txt" 2>/dev/null || true
( cd "${WF}" && git rev-parse HEAD 2>/dev/null || echo "not a git checkout" ) > "${prov}/pipeline_git_commit.txt"
run_r -e 'writeLines(capture.output(sessionInfo()), file.path(Sys.getenv("ANALYSIS"), "atac", "provenance", "sessionInfo.txt"))'
if [ -n "${ATAC_CONTAINER:-}" ] && [ -s "${ATAC_CONTAINER}" ]; then
  echo "container: ${ATAC_CONTAINER}" > "${prov}/environment_atac_snapshot.yml"
  sha256sum "${ATAC_CONTAINER}" > "${prov}/environment_atac_lock.txt"
else
  conda env export > "${prov}/environment_atac_snapshot.yml"
  conda list --explicit > "${prov}/environment_atac_lock.txt"
fi
echo "run completed: $(date -Is)  job=${SLURM_JOB_ID}  pipeline=$(cat "${WF}/VERSION" 2>/dev/null)" >> "${prov}/run_history.log"
echo "==== provenance written to ${prov} ===="
echo "==== ATAC series complete. Optional next: join_rna_atac.sbatch (needs the RNA track's 06 output); join_multiome.sbatch for 10x Multiome ===="
