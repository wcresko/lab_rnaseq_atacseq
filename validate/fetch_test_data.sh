#!/bin/bash
# validate/fetch_test_data.sh - download small public 10x data sets for a
# validated end-to-end run of the workflow (item 1 of the 2026-12 audit).
# Run on a login node (needs internet); ~2-3 GB total.
#
#   RNA:  10x "PBMC 1k (v3 chemistry)" FASTQs, human, 1,000 cells. Small enough
#         for Cell Ranger count in ~1 h on 16 cores. Reference: the 10x GRCh38
#         2024-A prebuilt reference (so 01 mkref can be SKIP_REF=1) or build
#         from the FASTA+GTF below to exercise 01.
#   ATAC: 10x "500 Peripheral blood mononuclear cells (ATAC v1.1)" FASTQs.
#
# These are human, so the non-model paths (eggNOG, ortholog table) are
# exercised by passing the human proteome through 13 as if it were unknown.
# Usage: bash fetch_test_data.sh <dest_dir> [rna|atac|all]
set -euo pipefail
dest=${1:?dest_dir}; what=${2:-all}; mkdir -p "$dest"; cd "$dest"
get() { [ -s "$(basename "$1")" ] || curl -L -O --retry 3 "$1"; }
if [ "$what" = rna ] || [ "$what" = all ]; then
  mkdir -p rna && cd rna
  # dataset page: https://www.10xgenomics.com/datasets/1-k-pbm-cs-from-a-healthy-donor-v-3-chemistry-3-standard-3-0-0
  get https://cf.10xgenomics.com/samples/cell-exp/3.0.0/pbmc_1k_v3/pbmc_1k_v3_fastqs.tar
  tar -xf pbmc_1k_v3_fastqs.tar && echo "RNA FASTQs in $dest/rna/pbmc_1k_v3_fastqs"
  # prebuilt reference (GRCh38 2024-A, ~11 GB) - or build your own with 01
  get https://cf.10xgenomics.com/supp/cell-exp/refdata-gex-GRCh38-2024-A.tar.gz
  cd ..
fi
if [ "$what" = atac ] || [ "$what" = all ]; then
  mkdir -p atac && cd atac
  # dataset page: https://www.10xgenomics.com/datasets/500-peripheral-blood-mononuclear-cells-pbm-cs-from-a-healthy-donor-next-gem-v-1-1-1-1-standard-2-0-0
  get https://cf.10xgenomics.com/samples/cell-atac/2.0.0/atac_pbmc_500_nextgem/atac_pbmc_500_nextgem_fastqs.tar
  tar -xf atac_pbmc_500_nextgem_fastqs.tar && echo "ATAC FASTQs in $dest/atac/atac_pbmc_500_nextgem_fastqs"
  get https://cf.10xgenomics.com/supp/cell-atac/refdata-cellranger-arc-GRCh38-2024-A.tar.gz
  cd ..
fi
cat <<EOT

Next:
  cp validate/config_test.sh config/config.sh      # or merge: WORK, FASTQ_DIR, CR_REF, samples
  cp validate/samples_test.tsv config/samples.tsv
  bash scripts/00_stage_check.sh && cd scripts && SKIP_REF=1 ./submit_all.sh
  bash validate/validate_run.sh                    # compares outputs to expected/
EOT
