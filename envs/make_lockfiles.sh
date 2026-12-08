#!/bin/bash
# make_lockfiles.sh - freeze the exact package builds of every workflow env.
# Run on a login node after building the envs; commit the *.lock.txt files.
# Rebuild an identical env later with:
#   conda create --name <name> --file environment_r.lock.txt
# (explicit lock files are platform-specific: linux-64 here, Talapas.)
set -euo pipefail
cd "$(dirname "$0")"
module load miniconda3/20260319 2>/dev/null || true
eval "$(conda shell.bash hook)" 2>/dev/null || true
for yml in environment_*.yml; do
  name=$(grep -m1 '^name:' "$yml" | awk '{print $2}')
  if conda env list | awk '{print $1}' | grep -qx "$name"; then
    conda list --explicit -n "$name" > "${yml%.yml}.lock.txt"
    conda env export -n "$name" --no-builds > "${yml%.yml}.export.yml"
    echo "locked $name -> ${yml%.yml}.lock.txt"
  else
    echo "skip $yml: env $name not built"
  fi
done
echo "Record the date in CHANGELOG.md and commit the lock files."
