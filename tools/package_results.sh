#!/bin/bash
# tools/package_results.sh - bundle a run's objects, tables and provenance for Dryad / a reviewer.
#
# In plain words:
#   Journals want the analysed objects and the exact settings, not just the
#   FASTQs in GEO. This collects, from one run, the annotated Seurat object(s),
#   the h5ad export, every results table, the provenance folder, the config and
#   sample sheet (and the ortholog table if one was used) into
#   <out>/<run_id>_bundle/, writes a README with versions, and an md5 list.
#   Nothing is deleted or moved; the bundle is a copy. Upload the folder (or
#   the .tar) to Dryad with the manuscript; cite the DOI next to the GEO accession.
#
# Usage, from scripts/:   ../tools/package_results.sh [out_dir] [--tar] [--archive]
#   out_dir default: ${WORK}/deposit      --tar also writes <bundle>.tar (no compression; .rds are already compressed)
#   --archive: the .tar plus its sha256 go to ${ARCHIVE_DIR} (config.sh; default ${LAB_SHARED}/archive)
#              for long-term keeping, and the LSRS request line is printed (handbook learn/data_management#archive)
# preflight: builtin PACKAGE_GTF
set -euo pipefail
cd "$(dirname "$0")/../scripts"; source ../config/config.sh
out="${WORK}/deposit"; tar_it=0; archive=0
for a in "$@"; do case "$a" in --tar) tar_it=1;; --archive) tar_it=1; archive=1;; -h|--help) sed -n 2,16p "$0"; exit 0;; *) out="$a";; esac; done
run_id=$(basename "${WORK}"); b="${out}/${run_id}_bundle"; mkdir -p "${b}/objects" "${b}/tables" "${b}/provenance" "${b}/config"
copy() { [ -e "$1" ] && { cp -r "$1" "$2"; echo "  + $(basename "$1")"; } || true; }
echo "== packaging ${run_id} -> ${b}"
# objects: the annotated object(s), the velocity export, ATAC / bulk objects when present
for f in 06_annotated.rds 10_for_velocity.h5ad 10_trajectory.rds A06_annotated.rds A07_linked.rds J01_joint.rds B04_dds.rds BA04_da.rds 17_cross_species_de.rds; do copy "${DATA}/${f}" "${b}/objects/"; done
[ -d "${DATA}/cross" ] && copy "${DATA}/cross/cross_integrated.rds" "${b}/objects/"
# tables and figures: everything under output/ except big intermediates
rsync_like() { (cd "${OUT}" && find . -type f \( -name '*.tsv' -o -name '*.csv' -o -name '*.txt' -o -name '*.pdf' -o -name '*.png' -o -name '*.html' -o -name '*.bed' -o -name '*.gmt' \) -size -200M -print0 | tar --null -T - -cf - ) | tar -C "${b}/tables" -xf -; }
rsync_like; echo "  + output tables/figures: $(find "${b}/tables" -type f | wc -l) files"
[ -d "${WORK}/analysis/atac/output" ] && { mkdir -p "${b}/tables/atac"; (cd "${WORK}/analysis/atac/output" && find . -type f -size -200M -print0 | tar --null -T - -cf -) | tar -C "${b}/tables/atac" -xf -; }
# provenance + config
[ -d "${ANALYSIS}/provenance" ] && { cp -r "${ANALYSIS}/provenance/." "${b}/provenance/"; echo "  + provenance/"; }
[ -d "${WORK}/analysis/atac/provenance" ] && { mkdir -p "${b}/provenance_atac"; cp -r "${WORK}/analysis/atac/provenance/." "${b}/provenance_atac/"; echo "  + provenance_atac/"; }
copy ../config/decisions.md "${b}/config/"
copy ../config/config.sh "${b}/config/"; copy "${SAMPLES_TSV}" "${b}/config/"; copy ../VERSION "${b}/config/pipeline_version.txt"
[ -n "${ORTHOLOG_TABLE:-}" ] && copy "${ORTHOLOG_TABLE}" "${b}/config/"
[ -n "${GENOME_GTF:-}" ] && [ "${PACKAGE_GTF:-0}" = "1" ] && copy "${GENOME_GTF}" "${b}/config/"
# README with versions
ver=$(cat ../VERSION 2>/dev/null || echo "?"); commit=$(cat "${ANALYSIS}/provenance/pipeline_git_commit.txt" 2>/dev/null | cut -c1-8 || echo "?")
seurat=$(grep -o "Seurat_[0-9.]*" "${ANALYSIS}/provenance/sessionInfo.txt" 2>/dev/null | head -1 | sed 's/Seurat_//' || echo "?")
cat > "${b}/README.md" <<EOR
# ${run_id}: analysed data bundle

Species: ${SPECIES:-?}. Produced with the Cresko Lab scRNA-seq workflow v${ver} (commit ${commit}),
https://github.com/wcresko/lab_rnaseq_atacseq, on the University of Oregon Talapas cluster. Packaged $(date -I).

- objects/      Seurat (.rds; Seurat ${seurat:-?}) and AnnData (.h5ad) objects. \`readRDS()\` in R; \`anndata.read_h5ad()\` in Python.
                06_annotated.rds carries per-cell metadata (sample, condition, cluster, celltype, QC) and the integrated embedding.
- tables/       every results table and figure the run produced, in the pipeline's step folders (03_qc ... 14_enrichment).
- provenance/   config_used.sh, samples_used.tsv, sessionInfo.txt, environment lockfile, pipeline version and commit.
- config/       the config, sample sheet, decision log (decisions.md) and the ortholog table used (if any).
- md5sum.txt    checksums of every file in this bundle.

Raw reads and count matrices are in GEO (accession in the paper). Column meanings: see the step pages of the workflow site.
EOR
(cd "${b}" && find . -type f ! -name md5sum.txt -print0 | xargs -0 md5sum > md5sum.txt)
du -sh "${b}" | sed 's/^/  size: /'
big=$(find "${b}" -type f -size +10G | wc -l); [ "${big}" -gt 0 ] && echo "  WARNING: ${big} file(s) over 10 GB; Dryad prefers smaller files (split objects by species)"
[ "${tar_it}" = "1" ] && { tar -C "${out}" -cf "${b}.tar" "$(basename "${b}")"; echo "  wrote ${b}.tar"; }
if [ "${archive}" = "1" ]; then
  ad="${ARCHIVE_DIR:-${LAB_SHARED:-/projects/${PIRG:-nereus}/shared}/archive}"; umask 002; mkdir -p "${ad}"
  (cd "${out}" && sha256sum "$(basename "${b}").tar" > "${b}.tar.sha256")
  cp "${b}.tar" "${b}.tar.sha256" "${ad}/" && echo "  archived to ${ad}/$(basename "${b}").tar (+ .sha256)"
  echo "  Long-term: ask RACS to move ${ad}/$(basename "${b}").tar to LSRS (ticket: racs@uoregon.edu, \$35/TB/yr) once the paper is out;"
  echo "  record the archive path in the registry (tools/registry_add.sh) and in config/decisions.md."
fi
echo "done. Upload ${b} to Dryad with the manuscript; the README is the file description."
