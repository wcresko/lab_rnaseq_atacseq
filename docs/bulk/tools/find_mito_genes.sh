#!/bin/bash
# tools/find_mito_genes.sh - find the mitochondrial genes in a reference GTF so
# MITO_PATTERN (config.sh) can be set for a non-model species.
# Usage: bash find_mito_genes.sh <genes.gtf> [mito_contig_name]
# Strategy: (1) a contig named like the mitochondrion (MT, chrM, mito, mtDNA,
# NC_ accessions you pass); (2) gene names matching the 13 standard mt protein
# genes (config/mito_genes/standard_names.txt). Prints gene_ids and a
# suggested MITO_PATTERN / MITO_GENES_FILE line.
set -euo pipefail
gtf=$1; contig=${2:-}
names=$(dirname "$0")/../config/mito_genes/standard_names.txt
echo "## contigs that look mitochondrial:"
cut -f1 "$gtf" | grep -v '^#' | sort -u | grep -iE '^(MT|chrM|chrMT|mito|mtDNA|mitochondrion)' || echo "(none by name)"
if [ -n "$contig" ]; then
  echo "## genes on contig $contig:"
  awk -v c="$contig" '$1==c && $3=="gene"' "$gtf" | grep -o 'gene_id "[^"]*"' | cut -d'"' -f2 | sort -u | tee /tmp/mito_ids.txt
  echo "## suggested config.sh:"
  echo "export MITO_PATTERN=\"\"   # names differ; use the file instead"
  echo "export MITO_GENES_FILE=\${WF}/config/mito_genes/${contig}_genes.txt   # copy /tmp/mito_ids.txt there"
fi
echo "## genes whose name matches a standard mt gene (ND1..6, COX1..3, ATP6/8, CYTB):"
pat=$(paste -sd'|' "$names")
grep -ioE "gene_name \"($pat)\"" "$gtf" | sort | uniq -c | sort -rn | head -40 || echo "(none)"
echo "## if these share a prefix (e.g. mt-, MT-), set: export MITO_PATTERN=\"^mt-\""
