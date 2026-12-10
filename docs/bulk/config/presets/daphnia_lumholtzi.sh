# shellcheck shell=bash
# config/presets/daphnia_lumholtzi.sh - Daphnia lumholtzi (the first species run)
# Sourced at the end of config/config.sh when SPECIES_PRESET=daphnia_lumholtzi.
# These repeat the config.sh defaults so the preset is a complete record.
export SPECIES=daphnia_lumholtzi
[ -d "${LAB_SHARED}/refs/${SPECIES}" ] && export REF_DIR=${LAB_SHARED}/refs/${SPECIES}
export GENOME_FASTA=${REF_DIR}/${SPECIES}.genome.fa
export GENOME_GTF=${REF_DIR}/${SPECIES}.genes.gtf
export CR_REF=${REF_DIR}/cellranger_${SPECIES}
export STAR_INDEX=${REF_DIR}/star_${SPECIES}
export SALMON_INDEX=${REF_DIR}/salmon_${SPECIES}
export BOWTIE2_INDEX=${REF_DIR}/bowtie2_${SPECIES}/${SPECIES}
export SAMPLE_TYPE=cells
export EXPECT_CELLS=8000
export COUNTER=cellranger                                   # starsolo if mkref fails on the scaffold count

# mito: crustacean annotations rarely name mito genes consistently; use the
# ID list from tools/find_mito_genes.sh (VERIFY once the GTF is final)
export MITO_PATTERN=""
export MITO_GENES_FILE=${REF_DIR}/mito_genes.txt            # VERIFY
export RIBO_PATTERN="^RP[SL]\\d"                            # VERIFY against GTF names
export QC_MAX_MT=0                                          # set after the 03 QC plots
export QC_MAX_COUNTS=0                                      # set after the 03 QC plots

# whole-animal suspensions carry food algae and gut microbes: screen before 02
export CONTAM_SCREEN=1                                      # tools/contamination_screen.sbatch (see learn/species/daphnia)

# species prep (tools/, after step 13 eggNOG has run once)
export ORTHOLOG_TABLE=${LAB_SHARED}/orthologs/${SPECIES}_orthologs.tsv   # tools/make_ortholog_table.R
export CC_GENES_TSV=${LAB_SHARED}/orthologs/cc_genes_${SPECIES}.tsv     # tools/make_cc_genes.R
export MARKER_SETS_TSV=${LAB_SHARED}/markers/${SPECIES}/fly_cell_atlas_markers.tsv   # tools/make_atlas_markers.R (Fly Cell Atlas via orthologs)
export STRESS_GENES_TSV=${LAB_SHARED}/markers/${SPECIES}/stress_genes.txt
export PROTEIN_FASTA=${REF_DIR}/${SPECIES}.proteins.fa               # for 13 eggNOG-mapper
export KEGG_ORG=""                                          # Daphnia pulex is "dpx" in KEGG; D. lumholtzi is not listed: "" = via orthologs

# ATAC
export ATAC_NON_NUCLEAR=""                                  # VERIFY mito contig name
export ATAC_GENOME_SIZE=""                                  # VERIFY: assembly size minus Ns
export ATAC_JASPAR_TAXGROUP=insects                         # closest JASPAR group for a crustacean
export ATAC_MOTIF_SOURCE=jaspar                             # cisbp once config/motifs/ has D. pulex
export SAMAP_ID_A=dl

# Accepted-run record (fill in after the first validated run):
#   cells after QC: tbd   clusters at CLUSTER_RES: tbd   date: tbd   pipeline: tbd
