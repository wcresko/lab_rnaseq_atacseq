# shellcheck shell=bash
# config/presets/pipefish.sh - Gulf pipefish, Syngnathus scovelli
# Sourced at the end of config/config.sh when SPECIES_PRESET=pipefish.
# Reference: NCBI RefSeq GCF_024217435.1 (Healey et al. 2024, 2026); NCBI GTFs
# need `cellranger mkgtf` filtering, which step 01 applies.
# Values marked VERIFY were filled from the annotation's conventions or from
# the lab's papers, not from a run of this pipeline.
export SPECIES=pipefish
# shared reference when the lab area has it (handbook learn/data_management), else this run's ref/
[ -d "${LAB_SHARED}/refs/${SPECIES}" ] && export REF_DIR=${LAB_SHARED}/refs/${SPECIES}
export GENOME_FASTA=${REF_DIR}/${SPECIES}.genome.fa
export GENOME_GTF=${REF_DIR}/${SPECIES}.genes.gtf
export CR_REF=${REF_DIR}/cellranger_${SPECIES}
export STAR_INDEX=${REF_DIR}/star_${SPECIES}
export SALMON_INDEX=${REF_DIR}/salmon_${SPECIES}
export BOWTIE2_INDEX=${REF_DIR}/bowtie2_${SPECIES}/${SPECIES}
export SAMPLE_TYPE=cells
export EXPECT_CELLS=8000

# The assembly has NO mitochondrial sequence: append the mito genome before
# building any reference (as Healey et al. 2024 did), otherwise percent.mt is 0.
export MITO_FASTA=${REF_DIR}/NC_065499.1.fa                 # NCBI RefSeq Gulf pipefish mitogenome (VERIFY downloaded)
export MITO_GTF=${REF_DIR}/NC_065499.1.gtf                  # its gene annotation, converted to GTF (VERIFY)
export MITO_PATTERN="^(COX|ND|ATP|CYTB)"                    # NCBI mito gene names (VERIFY against MITO_GTF)
export MITO_GENES_FILE=""
export RIBO_PATTERN="^(rp[sl]|RP[SL])\\d"                   # VERIFY case in the GTF

# QC thresholds the lab's pipefish atlas used (Healey 2024 eLife): 500-9000 genes,
# <1e5 counts, <10 % mito. QC_MODE=both applies these AND per-sample MADs.
export QC_MIN_FEATURES=500
export QC_MAX_FEATURES=9000
export QC_MAX_COUNTS=100000
export QC_MAX_MT=10

# annotation resources (shared area; built by tools/, see learn/species/pipefish)
export ORTHOLOG_TABLE=${LAB_SHARED}/orthologs/${SPECIES}_orthologs.tsv   # tools/make_ortholog_table.R (genespace mode preferred)
export CC_GENES_TSV=${LAB_SHARED}/orthologs/cc_genes_${SPECIES}.tsv     # tools/make_cc_genes.R
export MARKER_SETS_TSV=${LAB_SHARED}/markers/${SPECIES}/zebrafish_atlas_markers.tsv   # tools/make_atlas_markers.R
export STRESS_GENES_TSV=${LAB_SHARED}/markers/${SPECIES}/stress_genes.txt            # tools/make_stress_genes.R
export PROTEIN_FASTA=${REF_DIR}/${SPECIES}.proteins.fa
export KEGG_ORG=""                                          # VERIFY: KEGG organism code for S. scovelli if listed; "" = via human orthologs

# ATAC
export ATAC_NON_NUCLEAR="NC_065499.1"                       # the appended mito contig (VERIFY header name)
export ATAC_GENOME_SIZE=""                                  # VERIFY: assembly size minus Ns
export ATAC_JASPAR_TAXGROUP=vertebrates
export ATAC_MOTIF_SOURCE=jaspar
export SAMAP_ID_A=ss

# Accepted-run record (fill in after the first validated run):
#   cells after QC: tbd   clusters at CLUSTER_RES: tbd   date: tbd   pipeline: tbd
#   Published atlas (eLife 2024): 2 samples, 35,785 cells after integration, 30 PCs.
