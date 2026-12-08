#!/bin/bash
#SBATCH --account=creskolab
# (fallback account; submit scripts pass --account=${PIRG} from config.sh, which overrides it)
#SBATCH --partition=compute
#SBATCH --job-name=geneext
#SBATCH --output=../logs/%x_%j.out
#SBATCH --error=../logs/%x_%j.err
#SBATCH --time=08:00:00
#SBATCH --nodes=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=64G
# -----------------------------------------------------------------------------
# tools/extend_gene_ends.sbatch - extend 3' UTRs in the GTF with GeneExt.
# 10x reads are 3'-biased; non-model annotations often stop at the stop codon,
# so a large fraction of reads land just downstream of genes and are not
# counted. GeneExt (Zolotarov et al. 2024) uses a BAM of the data itself to
# extend each gene's 3' end to where coverage drops. Typical gain: 10-40% more
# UMIs per cell in Daphnia/pipefish-type annotations.
# Needs: a first Cell Ranger run (02) for one or more samples (the BAM), and
# the GeneExt env: conda create -n geneext -c bioconda -c conda-forge geneext
# Usage (from scripts/):  sbatch ../tools/extend_gene_ends.sbatch <sample_id>
# Then: set GENOME_GTF=<out>/genes_extended.gtf in config.sh, delete the Cell Ranger
# reference (CR_REF), rerun 01 and 02.
# -----------------------------------------------------------------------------
set -euo pipefail
source "${SLURM_SUBMIT_DIR}/../config/config.sh"
sid=${1:?sample_id}
bam="${COUNTS}/${sid}/outs/possorted_genome_bam.bam"
[ -s "$bam" ] || { echo "no BAM for ${sid} (02 must run with --create-bam=true)"; exit 1; }
module purge; module load "${CONDA_MODULE}"
eval "$(conda shell.bash hook)" 2>/dev/null || true
conda activate geneext
out="${WORK}/ref/geneext_${sid}"; mkdir -p "$out"
geneext -g "${GENOME_GTF}" -b "$bam" -o "${out}/genes_extended.gtf" -m 10000 -j "${SLURM_CPUS_PER_TASK}" --output_dir "$out"
echo "==== extended GTF: ${out}/genes_extended.gtf  (report in ${out}/) ===="
echo "Next: export GENOME_GTF=${out}/genes_extended.gtf in config.sh; rm -r \${CR_REF}; rerun 01 + 02"
