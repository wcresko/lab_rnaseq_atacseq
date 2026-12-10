#!/bin/bash
#SBATCH --account=nereus
# (fallback account; submit scripts pass --account=${PIRG} from config.sh, which overrides it)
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
#   03_qc_merge.R            <- Module 01   (knee plots; SoupX optional; QC; merge)
#   04_doublets.R            <- lab addition (scDblFinder)
#   05_integrate_cluster.R   <- Modules 05+02 (cell cycle, Harmony, metrics,
#                                            resolution sweep, UMAP, clusters)
#   06_markers_annotate.R    <- Modules 03/04 (markers; marker-set scores;
#                                            annotation log / celltype map)
#   07_pseudobulk_de.R       <- Module 06   (DESeq2 on pseudobulk, contrasts)
#   08_diff_abundance.R      <- Module 08   (propeller + miloR)
#   09_wgcna.R               <- Module 14   (co-expression networks)
#   09b_hdwgcna.R            <- optional, HDWGCNA=1 (single-cell co-expression)
#   09c_wgcna_connectivity.R <- optional, WGCNA_MODE=cells + WGCNA_CONNECTIVITY=1
#   17_cross_species_de.R    <- optional, CROSS_SPECIES_DE=1 (needs a cross-species object)
#   10_trajectory_export.R   <- Module 15   (slingshot + .h5ad export)
#   10b_tradeseq.R           <- optional, TRADESEQ=1 (genes along pseudotime)
#   14_enrichment.R          <- runs only when EGGNOG_ANNOTATIONS is set
#                               (ORA + GSEA with GSEA=1)
#
# In plain words:
#   The one SLURM job that runs the R steps 03 to 14 in order. Each step saves a
#   checkpoint file and is skipped next time if that file exists, so a rerun
#   only repeats what you deleted. At the end it records exactly which software
#   and settings were used.
#
# Checkpointed: each step writes to ${DATA} and is SKIPPED on re-runs if its
# output exists - delete a checkpoint (and everything downstream of it) to redo.
#
# Submit FROM scripts/ AFTER 02 completes:  sbatch run_R_steps.sbatch
# Typical first pass: let 03 run, inspect ${OUT}/03_qc/, tighten QC_* in
# config.sh, rm -f ${DATA}/0[3-9]_* ${DATA}/1[04]_*, resubmit. Same loop for
# CELLTYPE_MAP after reviewing 06 markers.
#
# R_CONTAINER (config.sh): when set to an Apptainer image, every Rscript runs
# inside it instead of the conda env (see containers/).
# -----------------------------------------------------------------------------
set -euo pipefail
source "${SLURM_SUBMIT_DIR}/../config/config.sh"

module purge
module load "${CONDA_MODULE}"
eval "$(conda shell.bash hook)" 2>/dev/null || true
if [ -n "${R_CONTAINER:-}" ] && [ -s "${R_CONTAINER}" ]; then
  echo "==== running R steps inside ${R_CONTAINER} ===="
  run_r() { apptainer exec --bind "${WORK}" --bind "${WF}" "${R_CONTAINER}" Rscript "$@"; }
else
  conda activate "${R_ENV}"
  run_r() { Rscript "$@"; }
fi
export R_LIBS_USER=""
# sceasy (10) reaches the Python env through reticulate:
export RETICULATE_PYTHON="${PY_ENV_PATH}/bin/python"

[ "${TEST_MODE:-0}" = "1" ] && echo "#### TEST_MODE=1: subsampling to ${TEST_CELLS} cells/sample - wiring check, not science ####"

cd "${SLURM_SUBMIT_DIR}"

declare -A checkpoint=(
  [03_qc_merge.R]="${DATA}/03_merged_qc.rds"
  [04_doublets.R]="${DATA}/04_merged_dedoub.rds"
  [05_integrate_cluster.R]="${DATA}/05_integrated.rds"
  [06_markers_annotate.R]="${DATA}/06_annotated.rds"
  [07_pseudobulk_de.R]="${DATA}/07_dds.rds"
  [08_diff_abundance.R]="${DATA}/08_milo.rds"
  [09_wgcna.R]="${DATA}/09_wgcna.rds"
  [09b_hdwgcna.R]="${DATA}/09b_hdwgcna.rds"
  [09c_wgcna_connectivity.R]="${DATA}/09c_connectivity.rds"
  [17_cross_species_de.R]="${DATA}/17_cross_species_de.rds"
  [10_trajectory_export.R]="${DATA}/10_for_velocity.h5ad"
  [10b_tradeseq.R]="${DATA}/10b_tradeseq.rds"
  [14_enrichment.R]="${DATA}/14_enrichment.rds"
)

steps=(03_qc_merge.R 04_doublets.R 05_integrate_cluster.R
       06_markers_annotate.R 07_pseudobulk_de.R 08_diff_abundance.R
       09_wgcna.R)
[ "${HDWGCNA:-0}" = "1" ] && steps+=(09b_hdwgcna.R)
[ "${WGCNA_CONNECTIVITY:-0}" = "1" ] && [ "${WGCNA_MODE:-samples}" = "cells" ] && steps+=(09c_wgcna_connectivity.R)
steps+=(10_trajectory_export.R)
[ "${TRADESEQ:-0}" = "1" ] && steps+=(10b_tradeseq.R)
if { [ -n "${EGGNOG_ANNOTATIONS:-}" ] && [ -s "${EGGNOG_ANNOTATIONS}" ]; } || [ "${GO_SOURCE:-eggnog}" = "ensembl" ]; then
  steps+=(14_enrichment.R)
else
  echo "==== 14 enrichment skipped (EGGNOG_ANNOTATIONS not set - see 13; or set GO_SOURCE=ensembl) ===="
fi
if [ "${CROSS_SPECIES_DE:-0}" = "1" ]; then
  if [ -s "${CROSS_SPECIES_OBJECT:-${DATA}/cross/cross_integrated.rds}" ]; then steps+=(17_cross_species_de.R)
  else echo "==== 17 cross-species DE skipped (CROSS_SPECIES_OBJECT not found - run tools/cross_species_integrate.R) ===="; fi
fi

for step in "${steps[@]}"; do
  if [ -e "${checkpoint[$step]}" ]; then
    echo "==== SKIP ${step} (checkpoint exists: ${checkpoint[$step]}) ===="
    continue
  fi
  echo "==== RUNNING ${step} ===="
  run_r "${step}"
  echo "==== FINISHED ${step} ===="
done

# ---- provenance: the methods-section receipt, automated ----------------------
prov="${ANALYSIS}/provenance"; mkdir -p "${prov}"
cp "${SLURM_SUBMIT_DIR}/../config/config.sh" "${prov}/config_used.sh"
cp "${SAMPLES_TSV}" "${prov}/samples_used.tsv"
cp "${WF}/VERSION" "${prov}/pipeline_version.txt" 2>/dev/null || true
( cd "${WF}" && git rev-parse HEAD 2>/dev/null || echo "not a git checkout" ) > "${prov}/pipeline_git_commit.txt"
run_r -e 'writeLines(capture.output(sessionInfo()), file.path(Sys.getenv("ANALYSIS"), "provenance", "sessionInfo.txt"))'
# versions of every package a step may load (also the optional ones loaded with ::), for the methods draft
run_r -e 'p <- c("Seurat","SeuratObject","harmony","SoupX","scDblFinder","DESeq2","edgeR","limma","miloR","WGCNA","hdWGCNA","slingshot","tradeSeq","clusterProfiler","fgsea","KEGGREST","UCell","lisi","CytoTRACE2","sctransform","scran","speckle","tximport","MuSiC","BayesPrism","reticulate"); v <- vapply(p, function(x) if (requireNamespace(x, quietly = TRUE)) as.character(packageVersion(x)) else NA_character_, ""); writeLines(paste(p, v, sep = "\t")[!is.na(v)], file.path(Sys.getenv("ANALYSIS"), "provenance", "package_versions.tsv"))'
if [ -n "${R_CONTAINER:-}" ] && [ -s "${R_CONTAINER}" ]; then
  echo "container: ${R_CONTAINER}" > "${prov}/environment_r_snapshot.yml"
  sha256sum "${R_CONTAINER}" > "${prov}/environment_r_lock.txt"
else
  conda env export > "${prov}/environment_r_snapshot.yml"
  conda list --explicit > "${prov}/environment_r_lock.txt"
fi
echo "run completed: $(date -Is)  job=${SLURM_JOB_ID}  pipeline=$(cat "${WF}/VERSION" 2>/dev/null)" >> "${prov}/run_history.log"
echo "==== provenance written to ${prov} ===="

echo "==== R series complete. Next: 11_velocyto.sbatch (if not yet run), then 12_velocity.sbatch, then render_report.sbatch ===="
echo "==== Optional: 15_cell_communication.sbatch (LIANA=1), 16_samap.sbatch (cross-species) ===="
