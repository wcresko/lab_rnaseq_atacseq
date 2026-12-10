#!/bin/bash
#SBATCH --account=nereus
# (fallback account; submit scripts pass --account=${PIRG} from config.sh, which overrides it)
#SBATCH --partition=compute
#SBATCH --job-name=bulk_R_steps
#SBATCH --output=../logs/%x_%j.out
#SBATCH --error=../logs/%x_%j.err
#SBATCH --time=12:00:00
#SBATCH --nodes=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=64G
# -----------------------------------------------------------------------------
# The bulk RNA-seq R series, after B03 has quantified every sample:
#   (MultiQC over the fastp and salmon/STAR reports, first)
#   B04_bulk_de.R              tximport -> DESeq2/edgeR/limma via design_spec()
#   14_enrichment.R --bulk     GO/KEGG ORA + GSEA on the B04 tables  (= "B05")
#   B06_bulk_vs_pseudobulk.R   bulk vs summed single-cell pseudobulk (BULK_COMPARE_SC=1
#                              and ${DATA}/06_annotated.rds present)
#   B07_bulk_deconvolution.R   cell-type proportions in bulk samples (BULK_DECONV=1)
#
# In plain words:
#   One SLURM job that runs the bulk statistics in order, each step checkpointed
#   like the single-cell R job: delete a checkpoint in ${BULK_DATA} to redo it.
#   The design, contrasts and enrichment code are the same ones the single-cell
#   track uses, so a bulk result and a pseudobulk result are directly comparable.
# -----------------------------------------------------------------------------
set -euo pipefail
source "${SLURM_SUBMIT_DIR}/../config/config.sh"
module purge; module load "${CONDA_MODULE}"
eval "$(conda shell.bash hook)" 2>/dev/null || true

# MultiQC (bulk env), one page over every sample's fastp and quant report
if [ -n "${BULK_CONTAINER:-}" ] && [ -s "${BULK_CONTAINER}" ]; then
  multiqc() { apptainer exec --bind "${WORK}" --bind "${WF}" "${BULK_CONTAINER}" multiqc "$@"; }
else
  conda activate "${BULK_ENV}"
fi
mkdir -p "${BULK_OUT}/B02_qc"
multiqc -q -f -o "${BULK_OUT}/B02_qc" "${COUNTS_BULK}" || echo "multiqc failed (non-fatal)"
conda deactivate 2>/dev/null || true

if [ -n "${R_CONTAINER:-}" ] && [ -s "${R_CONTAINER}" ]; then
  run_r() { apptainer exec --bind "${WORK}" --bind "${WF}" "${R_CONTAINER}" Rscript "$@"; }
else
  conda activate "${R_ENV}"; run_r() { Rscript "$@"; }
fi
export R_LIBS_USER=""
cd "${SLURM_SUBMIT_DIR}"

declare -A checkpoint=(
  [B04_bulk_de.R]="${BULK_DATA}/B04_dds.rds"
  [14_enrichment.R]="${BULK_DATA}/B05_enrichment.rds"
  [B06_bulk_vs_pseudobulk.R]="${BULK_DATA}/B06_compare.rds"
  [B07_bulk_deconvolution.R]="${BULK_DATA}/B07_deconv.rds"
)
steps=(B04_bulk_de.R)
if { [ -n "${EGGNOG_ANNOTATIONS:-}" ] && [ -s "${EGGNOG_ANNOTATIONS}" ]; } || [ "${GO_SOURCE:-eggnog}" = "ensembl" ]; then steps+=(14_enrichment.R)
else echo "==== B05 enrichment skipped (EGGNOG_ANNOTATIONS not set and GO_SOURCE is not ensembl) ===="; fi
[ "${BULK_COMPARE_SC:-0}" = "1" ] && [ -s "${DATA}/06_annotated.rds" ] && steps+=(B06_bulk_vs_pseudobulk.R)
[ "${BULK_DECONV:-0}" = "1" ] && steps+=(B07_bulk_deconvolution.R)

for step in "${steps[@]}"; do
  if [ -e "${checkpoint[$step]}" ]; then echo "==== SKIP ${step} (checkpoint exists) ===="; continue; fi
  echo "==== RUNNING ${step} ===="
  if [ "${step}" = "14_enrichment.R" ]; then run_r 14_enrichment.R --bulk; else run_r "${step}"; fi
  echo "==== FINISHED ${step} ===="
done

prov="${ANALYSIS}/provenance"; mkdir -p "${prov}"
cp "${SLURM_SUBMIT_DIR}/../config/config.sh" "${prov}/config_used_bulk.sh"
cp "${BULK_SAMPLES_TSV}" "${prov}/samples_bulk_used.tsv"
run_r -e 'writeLines(capture.output(sessionInfo()), file.path(Sys.getenv("ANALYSIS"), "provenance", "sessionInfo_bulk.txt"))'
echo "bulk run completed: $(date -Is)  job=${SLURM_JOB_ID}  pipeline=$(cat "${WF}/VERSION" 2>/dev/null)" >> "${prov}/run_history.log"
echo "==== bulk series complete: ${BULK_OUT} ===="
