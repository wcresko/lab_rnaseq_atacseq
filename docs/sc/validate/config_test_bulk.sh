# shellcheck shell=bash
# validate/config_test_bulk.sh - overrides for the validated BULK test runs
# (bulk RNA-seq B01-B07 and bulk ATAC-seq BA01-BA06). Source it AFTER
# config/config.sh and validate/config_test.sh (validate_run.sh does).
#
# The bulk test data are the nf-core test sets: Saccharomyces cerevisiae
# (Ensembl R64-1-1), 50,000 to 100,000 read pairs per sample, two conditions
# with two replicates each. They are tiny, so every bulk job finishes in
# minutes; the numbers they produce only prove the wiring, not the biology.
# Because the species differs from the single-cell test (human PBMC), B06 and
# B07 (bulk versus single cell, deconvolution) stay off here.
export SPECIES=yeast_test
export REF_DIR=${WORK}/testdata/bulk/ref
export GENOME_FASTA=${REF_DIR}/yeast_test.genome.fa     # bulk RNA: the nf-core sub-genome
export GENOME_GTF=${REF_DIR}/yeast_test.genes.gtf
export MITO_FASTA=""; export MITO_GTF=""
export SPECIES_PRESET=""
# bulk RNA-seq
export BULK_FASTQ_DIR=${WORK}/testdata/bulk/fastq
export BULK_SAMPLES_TSV=${WF}/validate/samples_test_bulk.tsv
export BULK_PAIRED=1
export BULK_QUANT=salmon
export BULK_LIBTYPE=A
export SALMON_INDEX=${REF_DIR}/salmon_${SPECIES}
export BULK_MIN_COUNTS=5
export BULK_COMPARE_SC=0
export BULK_DECONV=0
export GSEA=1
export KEGG=0
# bulk ATAC-seq (full yeast genome; its mito contig is named Mito in R64-1-1)
export BATAC_FASTQ_DIR=${WORK}/testdata/bulk_atac/fastq
export BATAC_SAMPLES_TSV=${WF}/validate/samples_test_bulk_atac.tsv
export BATAC_GENOME_FASTA=${WORK}/testdata/bulk_atac/ref/yeast_test.genome.fa   # used by the test only
export BOWTIE2_INDEX=${REF_DIR}/bowtie2_${SPECIES}/${SPECIES}
export ATAC_NON_NUCLEAR=Mito
export ATAC_GENOME_SIZE=""
export ATAC_BULK_PEAKS=both
export BATAC_CONSENSUS_MIN=2
export BATAC_MOTIFS=1
export ATAC_JASPAR_TAXGROUP=fungi
export BATAC_COMPARE_SC=0
# the ATAC test genome differs from the sub-genome used by the bulk RNA test:
# point GENOME_FASTA/GTF at it when running the bulk_atac test
if [ "${VALIDATE_TRACK:-}" = "bulk_atac" ]; then
  export GENOME_FASTA=${BATAC_GENOME_FASTA}
  export GENOME_GTF=${WORK}/testdata/bulk_atac/ref/yeast_test.genes.gtf
fi
# preflight: builtin VALIDATE_TRACK BATAC_GENOME_FASTA
