# config/presets/pipefish.sh - Gulf pipefish, Syngnathus scovelli
# Sourced at the end of config/config.sh when SPECIES_PRESET=pipefish.
# Reference: NCBI RefSeq Syngnathus scovelli assembly (VERIFY version); NCBI
# GTFs need `cellranger mkgtf` filtering, which step 01 applies.
export SPECIES=pipefish
export GENOME_FASTA=${WORK}/ref/${SPECIES}.genome.fa
export GENOME_GTF=${WORK}/ref/${SPECIES}.genes.gtf
export CR_REF=${WORK}/ref/cellranger_${SPECIES}
export SAMPLE_TYPE=cells
export EXPECT_CELLS=8000

# mito: NCBI names mito genes COX1, ND1, ATP6, CYTB (VERIFY)
export MITO_PATTERN="^(COX|ND|ATP|CYTB)"                    # VERIFY with tools/find_mito_genes.sh
export MITO_GENES_FILE=""
export RIBO_PATTERN="^(rp[sl]|RP[SL])\\d"                   # VERIFY case in the GTF
export QC_MAX_MT=0                                          # set after the 03 QC plots

export ORTHOLOG_TABLE=${WORK}/ref/orthologs/${SPECIES}_to_human.tsv   # tools/make_ortholog_table.R
export CC_GENES_TSV=${WORK}/ref/cc_genes_${SPECIES}.tsv               # tools/make_cc_genes.R
export PROTEIN_FASTA=${WORK}/ref/${SPECIES}.proteins.fa

# ATAC
export ATAC_NON_NUCLEAR=""                                  # VERIFY mito contig name
export ATAC_GENOME_SIZE=""                                  # VERIFY: assembly size minus Ns
export ATAC_JASPAR_TAXGROUP=vertebrates
export ATAC_MOTIF_SOURCE=jaspar
export SAMAP_ID_A=ss

# Accepted-run record (fill in after the first validated run):
#   cells after QC: tbd   clusters at CLUSTER_RES: tbd   date: tbd   pipeline: tbd
