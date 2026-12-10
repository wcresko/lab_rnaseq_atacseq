#!/bin/bash
#SBATCH --account=nereus
# (fallback account; submit scripts pass --account=${PIRG} from config.sh, which overrides it)
#SBATCH --partition=compute
#SBATCH --job-name=star_index
#SBATCH --output=../logs/%x_%j.out
#SBATCH --error=../logs/%x_%j.err
#SBATCH --time=08:00:00
#SBATCH --nodes=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=96G
# -----------------------------------------------------------------------------
# Step 01b - STAR index for STARsolo (COUNTER=starsolo), the alternative to
# Cell Ranger mkref (01). Same prepared reference (wf_ref.sh: mito appended,
# biotype-filtered GTF), so 02b counts against exactly what 02 would.
#
# In plain words:
#   Cell Ranger struggles with draft genomes made of thousands of scaffolds and
#   is slow to build. STAR indexes them in a fraction of the time and STARsolo
#   (02b) then produces the same filtered matrix layout, so every later step runs
#   unchanged. Choose with COUNTER=starsolo in config.sh.
#
# Out: ${STAR_INDEX}/ (STAR genome), ${STAR_INDEX}/genes.gtf (the GTF used)
# Checkpoint: skipped when ${STAR_INDEX}/SA exists.
# -----------------------------------------------------------------------------
set -euo pipefail
source "${SLURM_SUBMIT_DIR}/../config/config.sh"
source "${SLURM_SUBMIT_DIR}/wf_ref.sh"
module purge; module load "${CONDA_MODULE}"
eval "$(conda shell.bash hook)" 2>/dev/null || true
conda activate "${BULK_ENV}"          # STAR lives in the bulk env
if [ -s "${STAR_INDEX}/SA" ]; then echo "==== SKIP 01b (${STAR_INDEX}/SA exists) ===="; exit 0; fi
prepare_reference
mkdir -p "${STAR_INDEX}"
nref=$(grep -c '^>' "${REF_FASTA_USE}"); glen=$(awk '!/^>/{s+=length($0)} END{print s}' "${REF_FASTA_USE}")
# STAR manual: genomeChrBinNbits = min(18, log2(max(genomeLength/numberOfReferences, readLength)))
bits=$(python3 -c "import math; print(min(18, int(math.log2(max(${glen}/${nref}, 150)))))")
saidx=$(python3 -c "import math; print(min(14, int(math.log2(${glen})/2 - 1)))")
echo "==== STAR genomeGenerate: ${nref} contigs, ${glen} bp, genomeChrBinNbits=${bits}, genomeSAindexNbases=${saidx} ===="
STAR --runMode genomeGenerate --runThreadN "${SLURM_CPUS_PER_TASK}" --genomeDir "${STAR_INDEX}" \
     --genomeFastaFiles "${REF_FASTA_USE}" --sjdbGTFfile "${REF_GTF_USE}" --sjdbOverhang 149 \
     --genomeChrBinNbits "${bits}" --genomeSAindexNbases "${saidx}" --outTmpDir "${STAR_INDEX}/_tmp"
cp "${REF_GTF_USE}" "${STAR_INDEX}/genes.gtf"
echo "==== done: ${STAR_INDEX} ===="
