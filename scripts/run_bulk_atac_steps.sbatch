#!/bin/bash
#SBATCH --account=nereus
# (fallback account; submit scripts pass --account=${PIRG} from config.sh, which overrides it)
#SBATCH --partition=compute
#SBATCH --job-name=batac_R_steps
#SBATCH --output=../logs/%x_%j.out
#SBATCH --error=../logs/%x_%j.err
#SBATCH --time=12:00:00
#SBATCH --nodes=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=64G
# -----------------------------------------------------------------------------
# The bulk ATAC R series, after BA03 has counted every sample:
#   (MultiQC over fastp/bowtie2/picard/featureCounts reports, first)
#   BA04_bulk_atac_da.R     differential accessibility via design_spec() + run_de()
#   BA05_bulk_atac_motifs.R motif enrichment in differential peaks (BATAC_MOTIFS=1)
#   BA06_bulk_vs_scatac.R   overlap with the scATAC peaks (BATAC_COMPARE_SC=1, A05 present)
#
# In plain words:
#   One SLURM job that runs the bulk ATAC statistics in order, checkpointed in
#   ${BATAC_DATA}: delete a checkpoint to redo a step.
# -----------------------------------------------------------------------------
set -euo pipefail
source "${SLURM_SUBMIT_DIR}/../config/config.sh"
module purge; module load "${CONDA_MODULE}"
eval "$(conda shell.bash hook)" 2>/dev/null || true
if [ -n "${BULK_CONTAINER:-}" ] && [ -s "${BULK_CONTAINER}" ]; then
  multiqc() { apptainer exec --bind "${WORK}" --bind "${WF}" "${BULK_CONTAINER}" multiqc "$@"; }
else
  conda activate "${BULK_ENV}"
fi
mkdir -p "${BATAC_OUT}/BA02_qc"
multiqc -q -f -o "${BATAC_OUT}/BA02_qc" "${COUNTS_BATAC}" || echo "multiqc failed (non-fatal)"
# one QC table over all samples
{ head -1 "$(ls "${COUNTS_BATAC}"/*/qc.tsv | head -1)"; for f in "${COUNTS_BATAC}"/*/qc.tsv; do tail -n +2 "$f"; done; } > "${BATAC_OUT}/BA02_qc/qc_all_samples.tsv"
# BA04 rewrites this table with FRiP (BA03 frip.tsv) and a flags column against BATAC_MIN_*/BATAC_MAX_*
conda deactivate 2>/dev/null || true
if [ -n "${R_CONTAINER:-}" ] && [ -s "${R_CONTAINER}" ]; then
  run_r() { apptainer exec --bind "${WORK}" --bind "${WF}" "${R_CONTAINER}" Rscript "$@"; }
else
  conda activate "${ATAC_ENV:-${R_ENV}}"; run_r() { Rscript "$@"; }
fi
export R_LIBS_USER=""
cd "${SLURM_SUBMIT_DIR}"
declare -A checkpoint=(
  [BA04_bulk_atac_da.R]="${BATAC_DATA}/BA04_da.rds"
  [BA05_bulk_atac_motifs.R]="${BATAC_DATA}/BA05_motifs.rds"
  [BA06_bulk_vs_scatac.R]="${BATAC_DATA}/BA06_compare.rds"
)
steps=(BA04_bulk_atac_da.R)
[ "${BATAC_MOTIFS:-0}" = "1" ] && steps+=(BA05_bulk_atac_motifs.R)
[ "${BATAC_COMPARE_SC:-0}" = "1" ] && { [ -s "${ATAC_DATA}/A06_annotated.rds" ] || [ -s "${ATAC_DATA}/A05_integrated.rds" ]; } && steps+=(BA06_bulk_vs_scatac.R)
for step in "${steps[@]}"; do
  if [ -e "${checkpoint[$step]}" ]; then echo "==== SKIP ${step} (checkpoint exists) ===="; continue; fi
  echo "==== RUNNING ${step} ===="
  run_r "${step}"
  [ -e "${checkpoint[$step]}" ] || { echo "!! ${step} finished without writing ${checkpoint[$step]}"; exit 1; }
done
cp ../config/config.sh "${BATAC_OUT}/config_used_bulk_atac.sh"; cp "${BATAC_SAMPLES_TSV}" "${BATAC_OUT}/samples_bulk_atac_used.tsv"
run_r -e 'writeLines(capture.output(sessionInfo()), file.path(Sys.getenv("BATAC_OUT"), "sessionInfo_bulk_atac.txt"))' || true
echo "==== bulk ATAC R steps done: ${BATAC_OUT} ===="
