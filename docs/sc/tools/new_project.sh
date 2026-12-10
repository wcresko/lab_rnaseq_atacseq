#!/bin/bash
# tools/new_project.sh - start a new analysis from this workflow.
# Usage: bash tools/new_project.sh <run_id> [<dest_parent>]
#   run_id follows the lab rule  <species>_<tissue>_<year>_<initials>, e.g.
#   pipefish_embryo_2026_cmh (learn/registry). The run is appended to the
#   registry with status=test.
# Makes <dest_parent>/<project_name>/ with scripts/, config/, tools/, envs/,
# validate/, VERSION, report.qmd and an empty logs/; sets WORK in config.sh to the
# project name; initialises git so the project has its own history.
# Edit config/config.sh and config/samples.tsv next (see the Steps page).
set -euo pipefail
name=${1:?run_id  (<species>_<tissue>_<year>_<initials>)}; parent=${2:-$PWD}
echo "${name}" | grep -qE '^[a-z0-9]+_[a-z0-9]+_[0-9]{4}_[a-z]{2,4}$' || echo "note: '${name}' does not follow <species>_<tissue>_<year>_<initials> (learn/registry)"
src=$(cd "$(dirname "$0")/.." && pwd)
dest="${parent}/${name}"
[ -e "$dest" ] && { echo "$dest exists"; exit 1; }
mkdir -p "$dest"
for d in scripts config tools envs validate containers runs; do [ -d "$src/$d" ] && cp -r "$src/$d" "$dest/"; done
cp "$src/VERSION" "$src/report.qmd" "$dest/" 2>/dev/null || true
sed "s/<run_id>/${name}/" "$src/config/decisions_template.md" > "$dest/config/decisions.md" 2>/dev/null || true   # the decision log (learn/decisions)
mkdir -p "$dest/logs"; touch "$dest/logs/.gitkeep"
rm -f "$dest/config/config.sh.orig"
sed -i.bak "s#^export WORK=.*#export WORK=/projects/\${PIRG}/\${USER}/${name}   # run directory#" "$dest/config/config.sh" \
  && rm -f "$dest/config/config.sh.bak"
cat > "$dest/README.md" <<EOT
# ${name}
Analysis project created $(date +%F) from lab_scRNAseq_workflow $(cat "$src/VERSION" 2>/dev/null).
Workflow docs: https://wcresko.github.io/scrnaseq_pipeline/
1. Edit config/config.sh (WORK, SPECIES, GENOME_FASTA, GENOME_GTF, FASTQ_DIR, MITO_PATTERN).
2. Fill config/samples.tsv (sample_id fastq_sample condition replicate).
3. bash scripts/00_stage_check.sh, then cd scripts && ./submit_all.sh
EOT
cat > "$dest/.gitignore" <<EOT
logs/*
!logs/.gitkeep
.DS_Store
*.rds
*.h5ad
EOT
( cd "$dest" && git init -q && git add -A && git commit -qm "New project ${name} from lab_scRNAseq_workflow $(cat "$src/VERSION" 2>/dev/null)" )
sp=$(echo "${name}" | cut -d_ -f1); ti=$(echo "${name}" | cut -d_ -f2)
bash "$src/tools/registry_add.sh" --run-id "${name}" --species "${sp}" --tissue "${ti}" --track rna --status test \
     --work-path "/projects/\${PIRG}/\${USER}/${name}" --n-samples "" --delivery-date "" --raw-path "" < /dev/null >/dev/null 2>&1 \
  && echo "registered ${name} (status=test) in runs/registry.tsv" || true
echo "created $dest (git initialised). Next: edit $dest/config/config.sh"
