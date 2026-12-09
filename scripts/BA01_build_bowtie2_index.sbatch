#!/bin/bash
#SBATCH --account=nereus
# (fallback account; submit scripts pass --account=${PIRG} from config.sh, which overrides it)
#SBATCH --partition=compute
#SBATCH --job-name=batac_index
#SBATCH --output=../logs/%x_%j.out
#SBATCH --error=../logs/%x_%j.err
#SBATCH --time=12:00:00
#SBATCH --nodes=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=64G
# -----------------------------------------------------------------------------
# Step BA01 - bowtie2 index for bulk ATAC-seq, on the SAME reference the single-
# cell tracks use (wf_ref.sh: MITO_FASTA appended when set, so mitochondrial
# reads map there and can be removed by name).
#
# In plain words:
#   bowtie2 needs its own index of the genome. Built once per species into
#   ${BOWTIE2_INDEX} (under REF_DIR, or the lab's shared refs area when the
#   preset points there), then every bulk ATAC run reuses it.
#
# Out: ${BOWTIE2_INDEX}.*.bt2, ${REF_DIR}/REFERENCE_USED.md
# Checkpoint: skipped when ${BOWTIE2_INDEX}.1.bt2 exists.
# -----------------------------------------------------------------------------
set -euo pipefail
source "${SLURM_SUBMIT_DIR}/../config/config.sh"
source "${SLURM_SUBMIT_DIR}/wf_ref.sh"
module purge; module load "${CONDA_MODULE}"
eval "$(conda shell.bash hook)" 2>/dev/null || true
conda activate "${BULK_ENV}"
if [ -s "${BOWTIE2_INDEX}.1.bt2" ] || [ -s "${BOWTIE2_INDEX}.1.bt2l" ]; then
  echo "==== SKIP BA01 (${BOWTIE2_INDEX}.1.bt2 exists) ===="; exit 0; fi
prepare_reference            # exports REF_FASTA_USE (mito appended when MITO_FASTA is set)
mkdir -p "$(dirname "${BOWTIE2_INDEX}")"
echo "==== bowtie2-build ${REF_FASTA_USE} -> ${BOWTIE2_INDEX} ===="
bowtie2-build --threads "${SLURM_CPUS_PER_TASK}" "${REF_FASTA_USE}" "${BOWTIE2_INDEX}"
samtools faidx "${REF_FASTA_USE}"
cut -f1,2 "${REF_FASTA_USE}.fai" > "${BOWTIE2_INDEX}.chrom.sizes"
echo "==== done: $(ls "${BOWTIE2_INDEX}".*bt2* | wc -l) index files ===="
