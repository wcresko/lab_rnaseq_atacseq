#!/bin/bash
#SBATCH --account=nereus
# (fallback account; submit scripts pass --account=${PIRG} from config.sh, which overrides it)
#SBATCH --partition=compute
#SBATCH --job-name=cr_mkref
#SBATCH --output=../logs/%x_%j.out
#SBATCH --error=../logs/%x_%j.err
#SBATCH --time=08:00:00
#SBATCH --nodes=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=96G
# -----------------------------------------------------------------------------
# Step 01 (workshop Module 12) — build a Cell Ranger reference for a
# NON-MODEL species from FASTA + GTF. Run ONCE per species.
# Prereqs: GENOME_FASTA and GENOME_GTF staged where config.sh points (+ MITO_FASTA/
# MITO_GTF when the assembly lacks a mitochondrial contig, e.g. pipefish)
# (NCBI/Ensembl download; see the species notes on the Steps page for the Daphnia/
# stickleback/pipefish sources and GTF sanity checks).
#
# In plain words:
#   Cell Ranger cannot align reads to a bare genome; it needs an index built
#   from the genome sequence (FASTA) and the gene annotation (GTF). This job
#   builds that index once per species. Every later alignment, and every gene
#   name you will see, comes from it.
#
# Submit FROM the workflow scripts/ directory:  sbatch 01_build_reference.sbatch
# -----------------------------------------------------------------------------
set -euo pipefail
source "${SLURM_SUBMIT_DIR}/../config/config.sh"

# shared reference preparation: mito genome appended when MITO_FASTA is set,
# biotype filter when the GTF has gene_biotype (scripts/wf_ref.sh)
source "${SLURM_SUBMIT_DIR}/wf_ref.sh"
prepare_reference
GTF_USE="${REF_GTF_USE}"
mkdir -p "$(dirname "${CR_REF}")"
cd "$(dirname "${CR_REF}")"

"${CELLRANGER}" mkref \
  --genome="$(basename "${CR_REF}")" \
  --fasta="${REF_FASTA_USE}" \
  --genes="${GTF_USE}" \
  --nthreads="${SLURM_CPUS_PER_TASK}"

echo "==== mkref complete: ${CR_REF} ===="
