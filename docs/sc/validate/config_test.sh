# shellcheck shell=bash
# validate/config_test.sh - overrides for the validated test run. Source this
# AFTER config/config.sh (the validate_run.sh script does) or copy the lines in.
# The PBMC 1k set is listed twice as two "samples" so merge/integration/DE
# code paths run; DE is then meaningless (same data) and check_design will
# warn - that is expected. Steps 07/08 need >=2 levels of condition: they
# report "skipped", which validate_run.sh accepts.
export WORK=/projects/${PIRG}/${USER}/scrnaseq_validate
export WF=${WORK}/workflow
export SPECIES=homo_sapiens_test
export FASTQ_DIR=${WORK}/testdata/rna/pbmc_1k_v3_fastqs
export CR_REF=${WORK}/testdata/rna/refdata-gex-GRCh38-2024-A
export SAMPLES_TSV=${WF}/validate/samples_test.tsv
export EXPECT_CELLS=1000
export MITO_PATTERN="^MT-"
export RIBO_PATTERN="^RP[SL]"
export QC_MAX_MT=20
export TEST_MODE=1
export TEST_CELLS=800
export CC_GENES_TSV=${WF}/validate/cc_genes_human.tsv
export QC_MODE=both
export INTEGRATION_METRIC=1
export PROPELLER=1
export GSEA=1
# ATAC
export COUNTS_ATAC=${WORK}/counts_atac
export ATAC_SAMPLES_TSV=${WF}/validate/samples_test_atac.tsv
export ATAC_FASTQ_DIR=${WORK}/testdata/atac/atac_pbmc_500_nextgem_fastqs
export CR_ATAC_REF=${WORK}/testdata/atac/refdata-cellranger-arc-GRCh38-2024-A
