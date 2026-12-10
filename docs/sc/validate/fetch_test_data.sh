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
#   bulk: the nf-core/rnaseq test set (S. cerevisiae GSE110004, 50k read pairs
#         per sample, a sub-genome reference; ~20 MB) and the nf-core/atacseq
#         test set (S. cerevisiae GSE66386, 100k read pairs per sample, the
#         full R64-1-1 genome; ~70 MB). Files are renamed to the GC3F pattern
#         <prefix>_S1_L001_R1_001.fastq.gz that B02/BA02 expect. The condition
#         labels in validate/samples_test_bulk*.tsv follow the nf-core sample
#         sheets; they are for the wiring test, not for biology.
#
# These are human, so the non-model paths (eggNOG, ortholog table) are
# exercised by passing the human proteome through 13 as if it were unknown.
# Usage: bash fetch_test_data.sh <dest_dir> [rna|atac|bulk|bulk_atac|all]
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
nfc=https://raw.githubusercontent.com/nf-core/test-datasets
if [ "$what" = bulk ] || [ "$what" = all ]; then
  mkdir -p bulk/fastq bulk/ref && cd bulk
  # dataset page: https://github.com/nf-core/test-datasets/tree/rnaseq (README lists GSE110004)
  # prefix -> SRA run: WT1 SRR6357070, WT2 SRR6357072 (wild type); RAP1A SRR6357076, RAP1B SRR6357077 (Rap1 degron, IAA 30 min)
  for pair in WT1:SRR6357070 WT2:SRR6357072 RAP1A:SRR6357076 RAP1B:SRR6357077; do
    p=${pair%%:*}; srr=${pair##*:}
    for r in 1 2; do
      f=fastq/${p}_S1_L001_R${r}_001.fastq.gz
      [ -s "$f" ] || curl -L --retry 3 -o "$f" "$nfc/rnaseq/testdata/GSE110004/${srr}_${r}.fastq.gz"
    done
  done
  [ -s ref/yeast_test.genome.fa ] || curl -L --retry 3 -o ref/yeast_test.genome.fa "$nfc/rnaseq/reference/genome.fasta"
  [ -s ref/yeast_test.genes.gtf ] || curl -L --retry 3 -o ref/yeast_test.genes.gtf "$nfc/rnaseq/reference/genes.gtf"
  echo "bulk RNA FASTQs in $dest/bulk/fastq, reference in $dest/bulk/ref"
  cd ..
fi
if [ "$what" = bulk_atac ] || [ "$what" = all ]; then
  mkdir -p bulk_atac/fastq bulk_atac/ref && cd bulk_atac
  # dataset page: https://github.com/nf-core/test-datasets/tree/atacseq (README lists GSE66386, Schep et al. 2015)
  # prefix -> SRA run: OST0A SRR1822153, OST0B SRR1822154 (osmotic stress t=0); OST15A SRR1822157, OST15B SRR1822158 (t=15 min)
  for pair in OST0A:SRR1822153 OST0B:SRR1822154 OST15A:SRR1822157 OST15B:SRR1822158; do
    p=${pair%%:*}; srr=${pair##*:}
    for r in 1 2; do
      f=fastq/${p}_S1_L001_R${r}_001.fastq.gz
      [ -s "$f" ] || curl -L --retry 3 -o "$f" "$nfc/atacseq/testdata/${srr}_${r}.fastq.gz"
    done
  done
  [ -s ref/yeast_test.genome.fa ] || curl -L --retry 3 -o ref/yeast_test.genome.fa "$nfc/atacseq/reference/genome.fa"
  [ -s ref/yeast_test.genes.gtf ] || curl -L --retry 3 -o ref/yeast_test.genes.gtf "$nfc/atacseq/reference/genes.gtf"
  echo "bulk ATAC FASTQs in $dest/bulk_atac/fastq, reference in $dest/bulk_atac/ref"
  cd ..
fi
cat <<EOT

Next:
  cp validate/config_test.sh config/config.sh      # or merge: WORK, FASTQ_DIR, CR_REF, samples
  cp validate/samples_test.tsv config/samples.tsv
  bash scripts/00_stage_check.sh && cd scripts && SKIP_REF=1 ./submit_all.sh
  bash validate/validate_run.sh                    # compares outputs to expected/
Bulk tracks (yeast test data; source validate/config_test_bulk.sh after config.sh):
  cat validate/config_test.sh validate/config_test_bulk.sh >> config/config.sh   # or merge by hand
  STAGE_SKIP_RECORD=1 bash scripts/00_stage_check.sh bulk && cd scripts && ./submit_bulk.sh
  bash validate/validate_run.sh bulk
  VALIDATE_TRACK=bulk_atac STAGE_SKIP_RECORD=1 bash scripts/00_stage_check.sh bulk_atac && cd scripts && VALIDATE_TRACK=bulk_atac ./submit_bulk_atac.sh
  bash validate/validate_run.sh bulk_atac
EOT
