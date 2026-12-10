# shellcheck shell=bash
# config/presets/stickleback.sh - threespine stickleback, Gasterosteus aculeatus
# Sourced at the end of config/config.sh when SPECIES_PRESET=stickleback.
# Reference: NCBI GCF_016920845.1 with the annotation extended by scISOr-Seq
# reads (Healey et al. 2026; see learn/annotation_isoseq), or Ensembl
# GAculeatus_UGA_version5. Chromosome names in the GTF must match the FASTA (VERIFY).
export SPECIES=stickleback
[ -d "${LAB_SHARED}/refs/${SPECIES}" ] && export REF_DIR=${LAB_SHARED}/refs/${SPECIES}
export GENOME_FASTA=${REF_DIR}/${SPECIES}.genome.fa
export GENOME_GTF=${REF_DIR}/${SPECIES}.genes.gtf
export STICKLEBACK_ISOSEQ_GTF=${REF_DIR}/${SPECIES}.genes.isoseq_extended.gtf   # PLACEHOLDER: the scISOr-Seq-extended
                                                            # annotation from Healey et al. 2026 (Dryad; VERIFY the file
                                                            # and set GENOME_GTF to it for runs that should match the paper)
export CR_REF=${REF_DIR}/cellranger_${SPECIES}
export STAR_INDEX=${REF_DIR}/star_${SPECIES}
export SALMON_INDEX=${REF_DIR}/salmon_${SPECIES}
export BOWTIE2_INDEX=${REF_DIR}/bowtie2_${SPECIES}/${SPECIES}
export SAMPLE_TYPE=cells
export EXPECT_CELLS=8000

# mito: Ensembl fish annotations name mito genes "mt-nd1", "mt-co1" ... (VERIFY;
# NCBI-style names are "ND1", "COX1": then use "^(COX|ND|ATP|CYTB)")
export MITO_PATTERN="^mt-"                                  # VERIFY with tools/find_mito_genes.sh
export MITO_GENES_FILE=""
export RIBO_PATTERN="^rp[sl]\\d"                            # fish gene names are lower case (VERIFY)

# QC thresholds the lab's stickleback atlas used (Healey 2026 bioRxiv): 500-10000 genes,
# <1e5 counts, <5 % mito. QC_MODE=both applies these AND per-sample MADs.
export QC_MIN_FEATURES=500
export QC_MAX_FEATURES=10000
export QC_MAX_COUNTS=100000
export QC_MAX_MT=5

export ORTHOLOG_TABLE=${LAB_SHARED}/orthologs/${SPECIES}_orthologs.tsv   # tools/make_ortholog_table.R
export CC_GENES_TSV=${LAB_SHARED}/orthologs/cc_genes_${SPECIES}.tsv
export MARKER_SETS_TSV=${LAB_SHARED}/markers/${SPECIES}/zebrafish_atlas_markers.tsv
export STRESS_GENES_TSV=${LAB_SHARED}/markers/${SPECIES}/stress_genes.txt
export SEX_GENES_TSV=${LAB_SHARED}/markers/${SPECIES}/sex_genes.tsv       # chrXIX-linked genes (VERIFY list)
export PROTEIN_FASTA=${REF_DIR}/${SPECIES}.proteins.fa
export REPEATS_GTF=""                                       # worth setting: repeat-rich genome (11 velocyto -m)
export KEGG_ORG=""                                          # VERIFY: "gac"? check kegg.jp org list; "" = via human orthologs

# ATAC
export ATAC_NON_NUCLEAR="MT"                                # VERIFY contig name in the FASTA
export ATAC_GENOME_SIZE="4.3e8"                             # VERIFY: ~460 Mb assembly minus Ns
export ATAC_JASPAR_TAXGROUP=vertebrates
export ATAC_MOTIF_SOURCE=jaspar
export SAMAP_ID_A=ga

# Accepted-run record (fill in after the first validated run):
#   cells after QC: tbd   clusters at CLUSTER_RES: tbd   date: tbd   pipeline: tbd
