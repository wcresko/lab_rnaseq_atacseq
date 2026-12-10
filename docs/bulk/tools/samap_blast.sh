#!/bin/bash
# tools/samap_blast.sh - reciprocal BLAST maps for SAMap (16).
# Usage: bash samap_blast.sh <idA> <proteome_A.fa> <idB> <proteome_B.fa> <out_dir> [threads]
# ids are the two-letter codes set as SAMAP_ID_A/B; out_dir becomes SAMAP_BLAST_DIR.
# Uses blastp (proteomes) following SAMap's map_genes.sh convention; the
# protein ids must match the gene ids in the h5ad var_names (strip transcript
# suffixes first if needed). Runs for hours on a full proteome: submit it.
set -euo pipefail
A=$1; FA=$2; B=$3; FB=$4; out=$5; t=${6:-16}
mkdir -p "$out/${A}${B}"
makeblastdb -in "$FA" -dbtype prot -out "$out/${A}_db" >/dev/null
makeblastdb -in "$FB" -dbtype prot -out "$out/${B}_db" >/dev/null
blastp -query "$FA" -db "$out/${B}_db" -outfmt 6 -evalue 1e-6 -max_hsps 1 -num_threads "$t" > "$out/${A}${B}/${A}_to_${B}.txt"
blastp -query "$FB" -db "$out/${A}_db" -outfmt 6 -evalue 1e-6 -max_hsps 1 -num_threads "$t" > "$out/${A}${B}/${B}_to_${A}.txt"
echo "maps in $out/${A}${B}/ - set SAMAP_BLAST_DIR=$out"
