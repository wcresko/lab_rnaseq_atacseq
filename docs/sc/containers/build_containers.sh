#!/bin/bash
# containers/build_containers.sh - build the four Apptainer images (R, ATAC, Python, bulk).
# Talapas: `module load apptainer`; building needs --fakeroot (ask RACS to
# enable it for your account) or build on a laptop/VM and copy the .sif files.
# Usage: tools/run_tool.sh containers/build_containers.sh [dest_dir]   (a job, not the login node)
#        default dest: CONTAINER_DIR from config.sh (= ${LAB_SHARED}/containers)
set -euo pipefail
cd "$(dirname "$0")"
src=$(cd .. && pwd); export SLURM_SUBMIT_DIR="${src}/scripts"; source "${src}/config/config.sh" 2>/dev/null || true
dest=${1:-${CONTAINER_DIR:-/projects/${PIRG:-nereus}/shared/containers}}; umask 002; mkdir -p "$dest"
module load apptainer 2>/dev/null || true
for t in r atac python bulk; do
  echo "== building $t =="
  apptainer build --fakeroot "$dest/scrnaseq-$t.sif" "$t.def"
  sha256sum "$dest/scrnaseq-$t.sif" | tee -a "$dest/CHECKSUMS"
done
echo "Set R_CONTAINER/ATAC_CONTAINER/PY_CONTAINER/BULK_CONTAINER in config.sh to the .sif paths."
