# config/presets/daphnia_lumholtzi.sh - Daphnia lumholtzi (the first species run)
# Sourced at the end of config/config.sh when SPECIES_PRESET=daphnia_lumholtzi.
# These repeat the config.sh defaults so the preset is a complete record.
export SPECIES=daphnia_lumholtzi
export GENOME_FASTA=${WORK}/ref/${SPECIES}.genome.fa
export GENOME_GTF=${WORK}/ref/${SPECIES}.genes.gtf
export CR_REF=${WORK}/ref/cellranger_${SPECIES}
export SAMPLE_TYPE=cells
export EXPECT_CELLS=8000

# mito: crustacean annotations rarely name mito genes consistently; use the
# ID list from tools/find_mito_genes.sh (VERIFY once the GTF is final)
export MITO_PATTERN=""
export MITO_GENES_FILE=${WORK}/ref/mito_genes.txt          # VERIFY
export RIBO_PATTERN="^RP[SL]\\d"                            # VERIFY against GTF names
export QC_MAX_MT=0                                          # set after the 03 QC plots

# species prep (tools/, after step 13 eggNOG has run once)
export ORTHOLOG_TABLE=${WORK}/ref/orthologs/${SPECIES}_to_human.tsv   # tools/make_ortholog_table.R
export CC_GENES_TSV=${WORK}/ref/cc_genes_${SPECIES}.tsv               # tools/make_cc_genes.R
export PROTEIN_FASTA=${WORK}/ref/${SPECIES}.proteins.fa               # for 13 eggNOG-mapper

# ATAC
export ATAC_NON_NUCLEAR=""                                  # VERIFY mito contig name
export ATAC_GENOME_SIZE=""                                  # VERIFY: assembly size minus Ns
export ATAC_JASPAR_TAXGROUP=insects                         # closest JASPAR group for a crustacean
export ATAC_MOTIF_SOURCE=jaspar                             # cisbp once config/motifs/ has D. pulex
export SAMAP_ID_A=dl

# Accepted-run record (fill in after the first validated run):
#   cells after QC: tbd   clusters at CLUSTER_RES: tbd   date: tbd   pipeline: tbd
