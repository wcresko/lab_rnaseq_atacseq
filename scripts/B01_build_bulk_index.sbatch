#!/bin/bash
#SBATCH --account=nereus
# (fallback account; submit scripts pass --account=${PIRG} from config.sh, which overrides it)
#SBATCH --partition=compute
#SBATCH --job-name=bulk_index
#SBATCH --output=../logs/%x_%j.out
#SBATCH --error=../logs/%x_%j.err
#SBATCH --time=06:00:00
#SBATCH --nodes=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=64G
# -----------------------------------------------------------------------------
# Step B01 - build the bulk RNA-seq quantification index for this species, ONCE.
#
# In plain words:
#   Bulk reads are not aligned to the genome the way Cell Ranger does; salmon
#   matches them to the transcript sequences, with the genome as a "decoy" so
#   that reads from unannotated regions are not forced onto a gene. This job
#   builds that index from the same FASTA and GTF as step 01, so bulk and
#   single-cell counts refer to the same genes. With BULK_QUANT=star it builds
#   a STAR genome index instead (shared with 01b when COUNTER=starsolo).
#
# Uses MITO_FASTA/MITO_GTF exactly as 01 does (appended when set).
# Submit FROM scripts/:  sbatch ${SB_OPTS} B01_build_bulk_index.sbatch
# -----------------------------------------------------------------------------
set -euo pipefail
source "${SLURM_SUBMIT_DIR}/../config/config.sh"
module purge; module load "${CONDA_MODULE}"
eval "$(conda shell.bash hook)" 2>/dev/null || true
conda activate "${BULK_ENV}"

# shared reference-assembly step (mito append, GTF filter) lives in wf_ref.sh
source "${SLURM_SUBMIT_DIR}/wf_ref.sh"
prepare_reference            # sets REF_FASTA_USE and REF_GTF_USE

if [ "${BULK_QUANT}" = "star" ]; then
  if [ -s "${BULK_STAR_INDEX}/SA" ]; then echo "==== STAR index exists: ${BULK_STAR_INDEX} ===="; exit 0; fi
  mkdir -p "${BULK_STAR_INDEX}"
  nbits=$(python3 -c "import math,sys; L=sum(len(l.strip()) for l in open('${REF_FASTA_USE}') if not l.startswith('>')); n=sum(1 for l in open('${REF_FASTA_USE}') if l.startswith('>')); print(min(18, int(math.log2(max(L/n,1)))))")
  STAR --runMode genomeGenerate --runThreadN "${SLURM_CPUS_PER_TASK}" \
       --genomeDir "${BULK_STAR_INDEX}" --genomeFastaFiles "${REF_FASTA_USE}" \
       --sjdbGTFfile "${REF_GTF_USE}" --sjdbOverhang 149 --genomeChrBinNbits "${nbits}"
  echo "==== STAR index built: ${BULK_STAR_INDEX} (genomeChrBinNbits=${nbits}) ===="
  exit 0
fi

if [ -s "${SALMON_INDEX}/versionInfo.json" ]; then echo "==== salmon index exists: ${SALMON_INDEX} ===="; exit 0; fi
mkdir -p "$(dirname "${SALMON_INDEX}")"; cd "$(dirname "${SALMON_INDEX}")"
# transcript sequences from the GTF, then the decoy-aware "gentrome"
gffread "${REF_GTF_USE}" -g "${REF_FASTA_USE}" -w "${SPECIES}.transcripts.fa"
grep '^>' "${REF_FASTA_USE}" | cut -d ' ' -f1 | sed 's/>//' > decoys.txt
cat "${SPECIES}.transcripts.fa" "${REF_FASTA_USE}" > "${SPECIES}.gentrome.fa"
salmon index -t "${SPECIES}.gentrome.fa" -d decoys.txt -i "$(basename "${SALMON_INDEX}")" \
             -k 31 -p "${SLURM_CPUS_PER_TASK}"
# transcript -> gene map for tximport (B04)
awk -F'\t' '$3=="transcript" || $3=="exon"' "${REF_GTF_USE}" | \
  sed -n 's/.*gene_id "\([^"]*\)".*transcript_id "\([^"]*\)".*/\2\t\1/p' | sort -u > "${SALMON_INDEX}/tx2gene.tsv"
rm -f "${SPECIES}.gentrome.fa"
echo "==== salmon index built: ${SALMON_INDEX}; tx2gene: $(wc -l < "${SALMON_INDEX}/tx2gene.tsv") transcripts ===="
