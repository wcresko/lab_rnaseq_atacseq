# tests/bulk_smoke.R - checks the B04 (and, when present, B05) output of the simulated run
# from tools/make_test_bulk.py: the 30 planted genes are found and few others are.
# Run after B04_bulk_de.R with the same env.sh sourced:  Rscript tests/bulk_smoke.R
od <- file.path(Sys.getenv("BULK_OUT"), "B04_de")
r <- read.delim(file.path(od, "de_treatment_vs_control.tsv"))
sig <- r$gene[!is.na(r$padj) & r$padj < 0.05]
planted <- sprintf("gene%04d", 1:30)
hits <- sum(planted %in% sig); false <- sum(!sig %in% planted)
cat(sprintf("B04 (%s): %d of 30 planted genes significant, %d others\n", Sys.getenv("DE_METHOD"), hits, false))
stopifnot(hits >= 25, false <= 5,
          all(r$log2FoldChange[r$gene %in% planted & r$gene %in% sig] > 1),
          file.exists(file.path(od, c("counts_by_sample.tsv", "tpm_by_sample.tsv", "mapping_rates.tsv",
                                      "strandedness.tsv", "de_summary.tsv"))),
          file.exists(file.path(Sys.getenv("BULK_DATA"), "B04_dds.rds")))
b5 <- file.path(Sys.getenv("BULK_DATA"), "B05_enrichment.rds")
if (file.exists(b5)) {
  e <- readRDS(b5); ora <- e[[grep("^GO\\|", names(e))[1]]]
  top <- if (is.null(ora) || !nrow(as.data.frame(ora))) NA else as.data.frame(ora)$ID[1]
  cat("B05: top GO term", top, "\n")
  stopifnot(identical(top, "GO:0000001"))
}
cat("bulk smoke test OK\n")
