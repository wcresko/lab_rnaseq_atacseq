# tests/run_tests.R - run the unit tests (preflight step 11; .github/workflows/checks.yml)
#
# In plain words: the pieces of wf_common.R that decide what gets tested and how
# (design_spec, check_design, check_batches, filter_counts, the residual screen,
# species_col) are checked on tiny made-up tables, with no Seurat or Talapas.
# Usage: Rscript tests/run_tests.R      (needs testthat; the DE engine tests also need DESeq2/edgeR/limma and skip otherwise)
setwd(file.path(dirname(sub("--file=", "", grep("--file=", commandArgs(), value = TRUE))), ".."))
Sys.setenv(WORK = tempdir(), DE_FACTOR = "condition", DE_DESIGN = "~ condition", DE_REFERENCE = "", DE_CONTRASTS = "", DE_INTERACTIONS = "", DE_BLOCK = "", DE_SVA = "0")
library(testthat)
res <- test_dir("tests/testthat", reporter = "summary", stop_on_failure = TRUE)
