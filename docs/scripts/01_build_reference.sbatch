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
# Prereqs: GENOME_FASTA and GENOME_GTF staged where config.sh points
# (NCBI/Ensembl download; see RUN_GUIDE "Reference" section for the Daphnia/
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

mkdir -p "$(dirname "${CR_REF}")"
cd "$(dirname "${CR_REF}")"

# Filter the GTF to biotypes Cell Ranger understands — but ONLY if the GTF
# actually carries gene_biotype attributes: on an annotation without them the
# filter would strip every record and mkref would fail on an empty file.
GTF_USE="${GENOME_GTF}"
if grep -q 'gene_biotype' "${GENOME_GTF}"; then
  "${CELLRANGER}" mkgtf "${GENOME_GTF}" "${GENOME_GTF%.gtf}.filtered.gtf" \
    --attribute=gene_biotype:protein_coding \
    --attribute=gene_biotype:lncRNA
  GTF_USE="${GENOME_GTF%.gtf}.filtered.gtf"
  echo "mkgtf filter applied -> ${GTF_USE}"
else
  echo "no gene_biotype attributes in GTF - skipping mkgtf filter"
fi

"${CELLRANGER}" mkref \
  --genome="$(basename "${CR_REF}")" \
  --fasta="${GENOME_FASTA}" \
  --genes="${GTF_USE}" \
  --nthreads="${SLURM_CPUS_PER_TASK}"

echo "==== mkref complete: ${CR_REF} ===="
