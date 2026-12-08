#!/bin/bash
#SBATCH --account=creskolab
#SBATCH --partition=compute
#SBATCH --job-name=scrna_R_steps
#SBATCH --output=../logs/%x_%j.out
#SBATCH --error=../logs/%x_%j.err
#SBATCH --time=24:00:00
#SBATCH --nodes=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=128G
# -----------------------------------------------------------------------------
# The R analysis series (workshop Modules 01-08 pattern, run as in Modules
# 09-10, plus Modules 14-15's R halves and the non-model enrichment step):
#
#   03_qc_merge.R            <- Module 01   (SoupX optional; QC; merge)
#   04_doublets.R           <- lab addition (scDblFinder)
#   05_integrate_cluster.R   <- Modules 05+02 (harmony, UMAP, clusters)
#   06_markers_annotate.R    <- Modules 03/04 (markers; marker-set scores;
#                                                  optional celltype map)
#   07_pseudobulk_de.R       <- Module 06   (DESeq2 on pseudobulk)
#   08_diff_abundance.R      <- Module 08   (miloR)
#   09_wgcna.R               <- Module 14   (co-expression networks)
#   10_trajectory_export.R   <- Module 15   (slingshot + .h5ad export)
#   14_enrichment.R          <- runs only when EGGNOG_ANNOTATIONS is set
#
# Checkpointed: each step writes to ${DATA} and is SKIPPED on re-runs if its
# output exists — delete a checkpoint (and everything downstream of it) to redo.
#
# Submit FROM scripts/ AFTER 02 completes:  sbatch run_R_steps.sbatch
# Typical first pass: let 03 run, inspect ${OUT}/03_qc/, tighten QC_*
# in config.sh, rm -f ${DATA}/0[3-9]_* ${DATA}/1[04]_*, resubmit. Same loop for CELLTYPE_MAP after
# reviewing 06 markers.
# -----------------------------------------------------------------------------
set -euo pipefail
source "${SLURM_SUBMIT_DIR}/../config/config.sh"

module purge
module load "${CONDA_MODULE}"
eval "$(conda shell.bash hook)" 2>/dev/null || true
conda activate "${R_ENV}"
export R_LIBS_USER=""
# sceasy (10) reaches the Python env through reticulate:
export RETICULATE_PYTHON="${PY_ENV_PATH}/bin/python"

[ "${TEST_MODE:-0}" = "1" ] && echo "#### TEST_MODE=1: subsampling to ${TEST_CELLS} cells/sample — wiring check, not science ####"

cd "${SLURM_SUBMIT_DIR}"

declare -A checkpoint=(
  [03_qc_merge.R]="${DATA}/03_merged_qc.rds"
  [04_doublets.R]="${DATA}/04_merged_dedoub.rds"
  [05_integrate_cluster.R]="${DATA}/05_integrated.rds"
  [06_markers_annotate.R]="${DATA}/06_annotated.rds"
  [07_pseudobulk_de.R]="${DATA}/07_dds.rds"
  [08_diff_abundance.R]="${DATA}/08_milo.rds"
  [09_wgcna.R]="${DATA}/09_wgcna.rds"
  [10_trajectory_export.R]="${DATA}/10_for_velocity.h5ad"
  [14_enrichment.R]="${DATA}/14_enrichment.rds"
)

steps=(03_qc_merge.R 04_doublets.R 05_integrate_cluster.R
       06_markers_annotate.R 07_pseudobulk_de.R 08_diff_abundance.R
       09_wgcna.R 10_trajectory_export.R)
if [ -n "${EGGNOG_ANNOTATIONS:-}" ] && [ -s "${EGGNOG_ANNOTATIONS}" ]; then
  steps+=(14_enrichment.R)
else
  echo "==== 14 enrichment skipped (EGGNOG_ANNOTATIONS not set — see 13) ===="
fi

for step in "${steps[@]}"; do
  if [ -e "${checkpoint[$step]}" ]; then
    echo "==== SKIP ${step} (checkpoint exists: ${checkpoint[$step]}) ===="
    continue
  fi
  echo "==== RUNNING ${step} ===="
  Rscript "${step}"
  echo "==== FINISHED ${step} ===="
done

# ---- provenance: the methods-section receipt, automated ----------------------
prov="${ANALYSIS}/provenance"; mkdir -p "${prov}"
cp "${SLURM_SUBMIT_DIR}/../config/config.sh" "${prov}/config_used.sh"
cp "${SAMPLES_TSV}" "${prov}/samples_used.tsv"
Rscript -e 'writeLines(capture.output(sessionInfo()), file.path(Sys.getenv("ANALYSIS"), "provenance", "sessionInfo.txt"))'
conda env export > "${prov}/environment_r_snapshot.yml"
conda list --explicit > "${prov}/environment_r_lock.txt"
echo "run completed: $(date -Is)  job=${SLURM_JOB_ID}" >> "${prov}/run_history.log"
echo "==== provenance written to ${prov} ===="

echo "==== R series complete. Next: 11_velocyto.sbatch (if not yet run), then 12_velocity.sbatch, then render_report.sbatch ===="
