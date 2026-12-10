#!/bin/bash
# wf_ref.sh - shared reference preparation, sourced by 01, 01b, A01, B01, BA01.
#
# In plain words:
#   Every index this pipeline builds (Cell Ranger, STAR, salmon, bowtie2,
#   cellranger-atac) must be built from the SAME genome and annotation, with
#   the same fixes applied: the mitochondrial genome appended when the assembly
#   lacks one (MITO_FASTA/MITO_GTF), and the GTF filtered to the biotypes the
#   tools understand. This file does that once, so the fixes cannot drift apart.
#
# prepare_reference sets:
#   REF_FASTA_USE  the FASTA to index (original, or original + mito)
#   REF_GTF_USE    the GTF to index (filtered / + mito genes)
# and writes ${REF_DIR}/REFERENCE_USED.md recording what was done.
# preflight: builtin REF_FASTA_USE REF_GTF_USE
prepare_reference() {
  local fa="${GENOME_FASTA}" gtf="${GENOME_GTF}"
  mkdir -p "${REF_DIR}"
  if [ -n "${MITO_FASTA:-}" ]; then
    [ -s "${MITO_FASTA}" ] || { echo "!! MITO_FASTA=${MITO_FASTA} not found"; exit 1; }
    local mt_name; mt_name=$(head -1 "${MITO_FASTA}" | sed 's/^>//; s/ .*//')
    if grep -q "^>${mt_name}\( \|$\)" "${fa}"; then
      echo "mito contig ${mt_name} already present in ${fa}; not appending"
    else
      fa="${REF_DIR}/${SPECIES}.genome.with_mt.fa"
      [ -s "${fa}" ] || cat "${GENOME_FASTA}" "${MITO_FASTA}" > "${fa}"
      echo "appended mito genome ${mt_name} -> ${fa}"
      if [ -n "${MITO_GTF:-}" ] && [ -s "${MITO_GTF}" ]; then
        gtf="${REF_DIR}/${SPECIES}.genes.with_mt.gtf"
        [ -s "${gtf}" ] || { grep -v '^#' "${GENOME_GTF}"; grep -v '^#' "${MITO_GTF}"; } > "${gtf}"
        echo "appended mito genes -> ${gtf}"
      else
        echo "!! MITO_FASTA set but MITO_GTF empty: mito reads will align but percent.mt needs MITO_GENES_FILE or a pattern"
      fi
    fi
    [ -z "${ATAC_NON_NUCLEAR:-}" ] && echo "note: set ATAC_NON_NUCLEAR=${mt_name} in the preset for the ATAC tracks"
  fi
  # biotype filter (Cell Ranger mkgtf), only when the GTF carries gene_biotype
  if grep -q 'gene_biotype' "${gtf}" && [ -x "${CELLRANGER:-/nonexistent}" ]; then
    local f="${gtf%.gtf}.filtered.gtf"
    [ -s "${f}" ] || "${CELLRANGER}" mkgtf "${gtf}" "${f}" \
        --attribute=gene_biotype:protein_coding --attribute=gene_biotype:lncRNA
    gtf="${f}"; echo "mkgtf filter applied -> ${gtf}"
  elif grep -q 'gene_biotype' "${gtf}"; then
    local f="${gtf%.gtf}.filtered.gtf"
    [ -s "${f}" ] || grep -E 'gene_biotype "(protein_coding|lncRNA)"|^#' "${gtf}" > "${f}"
    gtf="${f}"; echo "biotype filter (grep) applied -> ${gtf}"
  else
    echo "no gene_biotype attributes in GTF - no biotype filter"
  fi
  export REF_FASTA_USE="${fa}" REF_GTF_USE="${gtf}"
  {
    echo "# Reference used ($(date -Is))"
    echo "GENOME_FASTA=${GENOME_FASTA}"; echo "GENOME_GTF=${GENOME_GTF}"
    echo "MITO_FASTA=${MITO_FASTA:-}"; echo "MITO_GTF=${MITO_GTF:-}"
    echo "fasta_used=${REF_FASTA_USE}"; echo "gtf_used=${REF_GTF_USE}"
    echo "contigs=$(grep -c '^>' "${REF_FASTA_USE}")  genes=$(awk -F'\t' '$3=="gene"' "${REF_GTF_USE}" | wc -l)"
  } > "${REF_DIR}/REFERENCE_USED.md"
}
