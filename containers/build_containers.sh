#!/bin/bash
# containers/build_containers.sh - build the three Apptainer images.
# Talapas: `module load apptainer`; building needs --fakeroot (ask RACS to
# enable it for your account) or build on a laptop/VM and copy the .sif files.
# Usage: bash build_containers.sh [dest_dir]   (default: /projects/$PIRG/shared/containers)
set -euo pipefail
cd "$(dirname "$0")"
dest=${1:-/projects/${PIRG:-creskolab}/shared/containers}; mkdir -p "$dest"
module load apptainer 2>/dev/null || true
for t in r atac python; do
  echo "== building $t =="
  apptainer build --fakeroot "$dest/scrnaseq-$t.sif" "$t.def"
  sha256sum "$dest/scrnaseq-$t.sif" | tee -a "$dest/CHECKSUMS"
done
echo "Set R_CONTAINER/ATAC_CONTAINER/PY_CONTAINER in config.sh to the .sif paths."
