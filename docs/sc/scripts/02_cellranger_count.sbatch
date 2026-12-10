#!/bin/bash
#SBATCH --account=nereus
# (fallback account; submit scripts pass --account=${PIRG} from config.sh, which overrides it)
#SBATCH --partition=compute
#SBATCH --job-name=cr_count
#SBATCH --output=../logs/%x_%A_%a.out
#SBATCH --error=../logs/%x_%A_%a.err
#SBATCH --time=24:00:00
#SBATCH --nodes=1
#SBATCH --cpus-per-task=24
#SBATCH --mem=128G
#SBATCH --array=1-4
# -----------------------------------------------------------------------------
# Step 02 (workshop Module 12) — cellranger count, ONE ARRAY TASK PER SAMPLE.
#
# Set --array=1-N to match the number of data rows in config/samples.tsv.
# Each task reads its row (sample_id = output name, fastq_sample = the sample
# prefix GC3F used in the FASTQ filenames) and runs cellranger count.
#
# In plain words:
#   This is the step that turns sequencing reads into a table of counts: for
#   each sample, how many RNA molecules of each gene were seen in each cell. It
#   also decides which barcodes are real cells and writes the web summary you
#   should open first.
#
# Submit FROM scripts/:  sbatch --array=1-$(($(wc -l < ../config/samples.tsv)-1)) 02_cellranger_count.sbatch
# -----------------------------------------------------------------------------
set -euo pipefail
source "${SLURM_SUBMIT_DIR}/../config/config.sh"

line=$(sed -n "$((SLURM_ARRAY_TASK_ID + 1))p" "${SAMPLES_TSV}" | tr -d '\r')
sample_id=$(echo "${line}"   | cut -f1)
fastq_sample=$(echo "${line}" | cut -f2)
[ -n "${sample_id}" ] || { echo "No row ${SLURM_ARRAY_TASK_ID} in ${SAMPLES_TSV}"; exit 1; }

# Checkpoint: a finished cellranger run is skipped on resubmission. To redo a
# sample, delete ${COUNTS}/<sample_id>/ (e.g. after rebuilding the reference).
if [ -s "${COUNTS}/${sample_id}/outs/metrics_summary.csv" ]; then
  echo "==== SKIP ${sample_id} (checkpoint exists: ${COUNTS}/${sample_id}/outs/metrics_summary.csv) ===="
  exit 0
fi

echo "==== cellranger count: ${sample_id} (FASTQ prefix: ${fastq_sample}) ===="
cd "${COUNTS}"

"${CELLRANGER}" count \
  --id="${sample_id}" \
  --transcriptome="${CR_REF}" \
  --fastqs="${FASTQ_DIR}" \
  --sample="${fastq_sample}" \
  --expect-cells="${EXPECT_CELLS}" \
  --chemistry="${CR_CHEMISTRY:-auto}" \
  --include-introns="${CR_INCLUDE_INTRONS:-true}" \
  --create-bam=true \
  --localcores="${SLURM_CPUS_PER_TASK}" \
  --localmem=120

echo "==== done: ${COUNTS}/${sample_id}/outs/ ===="
# Flag choices (documented for the methods section; see the step 02 guide):
#   --create-bam=true       REQUIRED: velocyto (step 11) reads the BAM.
#   --include-introns       true (Cell Ranger >= 7 default): intronic reads count
#                           toward genes. Essential for nuclei (SAMPLE_TYPE=nuclei),
#                           and it raises counts for cells too. Set CR_INCLUDE_INTRONS=
#                           false only to reproduce an old exon-only analysis.
#   --chemistry             auto-detected; set CR_CHEMISTRY when detection fails
#                           (e.g. SC3Pv3, SC3Pv4, SC5P-R2) or for a 5' library.
# A record of the flags used goes next to the outputs:
cat > "${COUNTS}/${sample_id}/outs/cellranger_flags_used.txt" <<EOF2
cellranger=${CELLRANGER}
sample_type=${SAMPLE_TYPE:-cells}
chemistry=${CR_CHEMISTRY:-auto}
include_introns=${CR_INCLUDE_INTRONS:-true}
create_bam=true
expect_cells=${EXPECT_CELLS}
reference=${CR_REF}
EOF2
