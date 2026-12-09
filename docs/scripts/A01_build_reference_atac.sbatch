#!/bin/bash
#SBATCH --account=nereus
# (fallback account; submit scripts pass --account=${PIRG} from config.sh, which overrides it)
#SBATCH --partition=compute
#SBATCH --job-name=cra_mkref
#SBATCH --output=../logs/%x_%j.out
#SBATCH --error=../logs/%x_%j.err
#SBATCH --time=08:00:00
#SBATCH --nodes=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=64G
# -----------------------------------------------------------------------------
# Step A01 (scATAC track; workshop Module 13) — build a Cell Ranger ATAC
# reference from the same FASTA + GTF the RNA track uses. Once per species.
# cellranger-atac is stricter than cellranger about the inputs:
#   - contig names may not contain underscores (RefSeq "NW_..." scaffolds do);
#   - the GTF needs gene_id, transcript_id AND gene_name attributes, and
#     "transcript" rows.
# This script checks both and stops with a clear message rather than letting
# mkref or count fail later.
#
# In plain words:
#   Builds the whole-genome index that cellranger-atac needs. The RNA reference
#   will not do: ATAC reads come from anywhere in the genome, not only from
#   genes, and the index also needs the transcription start sites used by the
#   quality metrics.
#
# Submit FROM scripts/:  sbatch A01_build_reference_atac.sbatch
# -----------------------------------------------------------------------------
set -euo pipefail
source "${SLURM_SUBMIT_DIR}/../config/config.sh"
# mito genome appended when MITO_FASTA is set; biotype filter (scripts/wf_ref.sh)
source "${SLURM_SUBMIT_DIR}/wf_ref.sh"
prepare_reference
GENOME_FASTA="${REF_FASTA_USE}"; GENOME_GTF="${REF_GTF_USE}"

# ---- input checks -------------------------------------------------------------
if grep '^>' "${GENOME_FASTA}" | cut -d' ' -f1 | grep -q '_'; then
  echo "!! FASTA contig names contain underscores; cellranger-atac count will fail."
  echo "   Rename contigs in BOTH the FASTA and GTF, replacing '_' with '.' (not '-', which
   Signac uses as a separator), then rerun the RNA reference too so names match."
  exit 1
fi
if grep '^>' "${GENOME_FASTA}" | cut -d' ' -f1 | grep -q -- '-'; then
  echo "!! FASTA contig names contain '-'; Signac (A03 onward) cannot parse peak names"
  echo "   like <contig>-<start>-<end>. Replace '-' in contig names (FASTA and GTF) with '.'."
  exit 1
fi
grep -v '^#' "${GENOME_GTF}" | awk '$3=="transcript"' | head -1 | grep -q . || {
  echo "!! GTF has no 'transcript' rows; add them (e.g. gffread -T --keep-genes) and rerun."; exit 1; }
grep -v '^#' "${GENOME_GTF}" | head -2000 | grep -q 'gene_name' || {
  echo "!! GTF lacks gene_name attributes; add gene_name (copy of gene_id is fine) and rerun."; exit 1; }

# ---- config file for mkref ------------------------------------------------------
mkdir -p "$(dirname "${CR_ATAC_REF}")"
cd "$(dirname "${CR_ATAC_REF}")"
nn=""
if [ -n "${ATAC_NON_NUCLEAR:-}" ]; then
  nn=$(echo "${ATAC_NON_NUCLEAR}" | sed 's/[^,][^,]*/"&"/g')
fi
cfg="$(basename "${CR_ATAC_REF}").config"
{
  echo "{"
  echo "    organism: \"${SPECIES}\""
  echo "    genome: [\"$(basename "${CR_ATAC_REF}")\"]"
  echo "    input_fasta: [\"${GENOME_FASTA}\"]"
  echo "    input_gtf: [\"${GENOME_GTF}\"]"
  [ -n "${nn}" ] && echo "    non_nuclear_contigs: [${nn}]"
  echo "}"
} > "${cfg}"
cat "${cfg}"

"${CELLRANGER_ATAC}" mkref --config="${cfg}"
echo "==== cellranger-atac mkref complete: ${CR_ATAC_REF} ===="
