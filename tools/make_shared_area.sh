#!/bin/bash
# tools/make_shared_area.sh - create the lab's shared area layout on Talapas.
#
# In plain words:
#   Makes /projects/${PIRG}/shared/ with the folders every run shares (refs,
#   eggnog_data, orthologs, markers, motifs, contamination, containers, envs,
#   validation, registry), a README from config/shared_layout.md, a SOURCES.md
#   stub in each, group-readable, with the PIRG group. Safe to rerun.
#
# Usage: bash tools/make_shared_area.sh [LAB_SHARED]
set -euo pipefail
src=$(cd "$(dirname "$0")/.." && pwd); export SLURM_SUBMIT_DIR="${src}/scripts"
source "${src}/config/config.sh" 2>/dev/null || true
S="${1:-${LAB_SHARED:-/projects/${PIRG:-nereus}/shared}}"
grp="is.racs.pirg.${PIRG:-nereus}"
mkdir -p "${S}"
for d in refs eggnog_data orthologs markers motifs contamination containers envs validation registry; do
  mkdir -p "${S}/${d}"
  [ -s "${S}/${d}/SOURCES.md" ] || printf "# %s\n\nWhat is here, where it came from (URL, version, date), who built it.\n" "${d}" > "${S}/${d}/SOURCES.md"
done
for sp in daphnia_lumholtzi stickleback pipefish; do mkdir -p "${S}/refs/${sp}"; done
cp "${src}/config/shared_layout.md" "${S}/README.md"
[ -s "${S}/registry/runs.tsv" ] || head -1 "${src}/runs/registry.tsv" > "${S}/registry/runs.tsv"
getent group "${grp}" >/dev/null 2>&1 && chgrp -R "${grp}" "${S}" 2>/dev/null || true
chmod -R g+rX,g+s "${S}" 2>/dev/null || true
echo "shared area ready: ${S}"; ls "${S}"
