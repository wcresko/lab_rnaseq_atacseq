# config/presets/stickleback.sh - threespine stickleback, Gasterosteus aculeatus
# Sourced at the end of config/config.sh when SPECIES_PRESET=stickleback.
# Reference: Ensembl GAculeatus_UGA_version5 (or the lab's own assembly);
# chromosome names in the GTF must match the FASTA (VERIFY).
export SPECIES=stickleback
export GENOME_FASTA=${WORK}/ref/${SPECIES}.genome.fa
export GENOME_GTF=${WORK}/ref/${SPECIES}.genes.gtf
export CR_REF=${WORK}/ref/cellranger_${SPECIES}
export SAMPLE_TYPE=cells
export EXPECT_CELLS=8000

# mito: Ensembl fish annotations name mito genes "mt-nd1", "mt-co1" ... (VERIFY;
# NCBI-style names are "ND1", "COX1": then use "^(COX|ND|ATP|CYTB)")
export MITO_PATTERN="^mt-"                                  # VERIFY with tools/find_mito_genes.sh
export MITO_GENES_FILE=""
export RIBO_PATTERN="^rp[sl]\\d"                            # fish gene names are lower case (VERIFY)
export QC_MAX_MT=0                                          # set after the 03 QC plots

export ORTHOLOG_TABLE=${WORK}/ref/orthologs/${SPECIES}_to_human.tsv   # tools/make_ortholog_table.R
export CC_GENES_TSV=${WORK}/ref/cc_genes_${SPECIES}.tsv               # tools/make_cc_genes.R
export PROTEIN_FASTA=${WORK}/ref/${SPECIES}.proteins.fa
export REPEATS_GTF=""                                       # worth setting: repeat-rich genome (11 velocyto -m)

# ATAC
export ATAC_NON_NUCLEAR="MT"                                # VERIFY contig name in the FASTA
export ATAC_GENOME_SIZE="4.3e8"                             # VERIFY: ~460 Mb assembly minus Ns
export ATAC_JASPAR_TAXGROUP=vertebrates
export ATAC_MOTIF_SOURCE=jaspar
export SAMAP_ID_A=ga

# Accepted-run record (fill in after the first validated run):
#   cells after QC: tbd   clusters at CLUSTER_RES: tbd   date: tbd   pipeline: tbd
