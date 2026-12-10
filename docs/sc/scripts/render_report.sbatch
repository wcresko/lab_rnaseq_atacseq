#!/bin/bash
#SBATCH --account=nereus
# (fallback account; submit scripts pass --account=${PIRG} from config.sh, which overrides it)
#SBATCH --partition=compute
#SBATCH --job-name=run_report
#SBATCH --output=../logs/%x_%j.out
#SBATCH --error=../logs/%x_%j.err
#SBATCH --time=01:00:00
#SBATCH --nodes=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=16G
# -----------------------------------------------------------------------------
# Render the one-page run report (report.qmd) against this run's outputs.
# Quarto ships inside the R env (conda-forge), so no laptop round-trip needed.
# Output: ${ANALYSIS}/run_report.html — self-contained, email/Slack-able.
# -----------------------------------------------------------------------------
#
# In plain words:
#   Builds the one-page HTML report of a run from its outputs, so the whole run
#   can be reviewed, emailed or attached to a lab notebook entry.
#
set -euo pipefail
source "${SLURM_SUBMIT_DIR}/../config/config.sh"

module purge
module load "${CONDA_MODULE}"
eval "$(conda shell.bash hook)" 2>/dev/null || true
conda activate "${R_ENV}"
export R_LIBS_USER=""

cd "${SLURM_SUBMIT_DIR}/.."
quarto render report.qmd -P workdir="${WORK}" --output run_report.html
mv run_report.html "${ANALYSIS}/run_report.html"
echo "==== report: ${ANALYSIS}/run_report.html ===="
