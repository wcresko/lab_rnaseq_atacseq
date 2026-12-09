#!/bin/bash
# containers/build_containers.sh - build the four Apptainer images (R, ATAC, Python, bulk).
# Talapas: `module load apptainer`; building needs --fakeroot (ask RACS to
# enable it for your account) or build on a laptop/VM and copy the .sif files.
# Usage: bash build_containers.sh [dest_dir]   (default: /projects/$PIRG/shared/containers)
set -euo pipefail
cd "$(dirname "$0")"
dest=${1:-/projects/${PIRG:-nereus}/shared/containers}; mkdir -p "$dest"
module load apptainer 2>/dev/null || true
for t in r atac python bulk; do
  echo "== building $t =="
  apptainer build --fakeroot "$dest/scrnaseq-$t.sif" "$t.def"
  sha256sum "$dest/scrnaseq-$t.sif" | tee -a "$dest/CHECKSUMS"
done
echo "Set R_CONTAINER/ATAC_CONTAINER/PY_CONTAINER/BULK_CONTAINER in config.sh to the .sif paths."
