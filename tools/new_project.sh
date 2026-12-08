#!/bin/bash
# tools/new_project.sh - start a new analysis from this workflow.
# Usage: bash tools/new_project.sh <project_name> [<dest_parent>]
# Makes <dest_parent>/<project_name>/ with scripts/, config/, tools/, envs/,
# validate/, VERSION, report.qmd and an empty logs/; sets WORK in config.sh to the
# project name; initialises git so the project has its own history.
# Edit config/config.sh and config/samples.tsv next (see RUN_GUIDE).
set -euo pipefail
name=${1:?project_name}; parent=${2:-$PWD}
src=$(cd "$(dirname "$0")/.." && pwd)
dest="${parent}/${name}"
[ -e "$dest" ] && { echo "$dest exists"; exit 1; }
mkdir -p "$dest"
for d in scripts config tools envs validate containers; do [ -d "$src/$d" ] && cp -r "$src/$d" "$dest/"; done
cp "$src/VERSION" "$src/report.qmd" "$dest/" 2>/dev/null || true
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
echo "created $dest (git initialised). Next: edit $dest/config/config.sh"
