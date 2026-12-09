#!/bin/bash
#SBATCH --account=nereus
# (fallback account; submit scripts pass --account=${PIRG} from config.sh, which overrides it)
#SBATCH --partition=compute
#SBATCH --job-name=eggnog
#SBATCH --output=../logs/%x_%j.out
#SBATCH --error=../logs/%x_%j.err
#SBATCH --time=24:00:00
#SBATCH --nodes=1
#SBATCH --cpus-per-task=24
#SBATCH --mem=96G
# -----------------------------------------------------------------------------
# Step 13 — eggNOG-mapper: GO/KEGG functional annotation of the species'
# proteome. Run ONCE per species; its output file is what 14 enrichment
# consumes. Prereqs: PROTEIN_FASTA set in config.sh; the eggnog databases
# downloaded to EGGNOG_DATA (see envs/environment_eggnog.yml header).
# After it finishes, set in config.sh:
#   EGGNOG_ANNOTATIONS=${WORK}/ref/eggnog/<SPECIES>.emapper.annotations
# and rerun run_R_steps.sbatch — 14 then runs automatically.
# -----------------------------------------------------------------------------
#
# In plain words:
#   Gives the species' genes functional labels (GO terms, descriptions) by
#   matching every protein to a database of orthologous groups. Human and mouse
#   have these labels ready-made; our species need this step once, and step 14
#   cannot run without it.
#
set -euo pipefail
source "${SLURM_SUBMIT_DIR}/../config/config.sh"

module purge
module load "${CONDA_MODULE}"
eval "$(conda shell.bash hook)" 2>/dev/null || true
conda activate "${EGGNOG_ENV}"

[ -s "${PROTEIN_FASTA}" ] || { echo "PROTEIN_FASTA not set/found: ${PROTEIN_FASTA}"; exit 1; }
outdir="${WORK}/ref/eggnog"; mkdir -p "${outdir}"

emapper.py -i "${PROTEIN_FASTA}" \
  --output "${SPECIES}" --output_dir "${outdir}" \
  --data_dir "${EGGNOG_DATA}" \
  --cpu "${SLURM_CPUS_PER_TASK}" --dbmem --override

echo "==== done: ${outdir}/${SPECIES}.emapper.annotations ===="
echo "Set EGGNOG_ANNOTATIONS to that path in config.sh to enable 14."
