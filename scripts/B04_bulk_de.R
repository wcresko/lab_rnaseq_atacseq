# B04_bulk_de.R - bulk RNA-seq differential expression: tximport (salmon) or STAR
# gene counts into DESeq2 / edgeR / limma through the SAME design_spec() the
# single-cell pseudobulk step (07) uses.
#
# In plain words:
#   Collects every sample's gene counts into one table, runs the same design and
#   contrasts as step 07 (DE_DESIGN, DE_FACTOR, DE_CONTRASTS), and writes one
#   results table per contrast plus a sample PCA. A bulk DE result and a
#   pseudobulk DE result from this pipeline are therefore directly comparable:
#   same genes, same model, same columns.
#
# In:  ${COUNTS_BULK}/<sample_id>/salmon/quant.sf  (BULK_QUANT=salmon; tx2gene from the index)
#      ${COUNTS_BULK}/<sample_id>/star/ReadsPerGene.out.tab (BULK_QUANT=star)
# Out: ${BULK_DATA}/B04_dds.rds (list: results per contrast, vst, counts, coldata,
#      design), ${BULK_OUT}/B04_de/ (counts_by_sample.tsv, de_<alt>_vs_<ref>.tsv,
#      de_summary.tsv, pca_samples.pdf, mapping_rates.tsv)
# Config: BULK_*, DE_DESIGN, DE_FACTOR, DE_REFERENCE, DE_CONTRASTS, DE_METHOD, LFC_SHRINK

source("wf_common.R")
COUNTS_BULK <- ev("COUNTS_BULK", file.path(WORK, "counts_bulk"))
BULK_DATA   <- ev("BULK_DATA", file.path(WORK, "analysis", "bulk", "data"))
BULK_OUT    <- ev("BULK_OUT",  file.path(WORK, "analysis", "bulk", "output"))
dir.create(BULK_DATA, recursive = TRUE, showWarnings = FALSE)
od <- file.path(BULK_OUT, "B04_de"); dir.create(od, recursive = TRUE, showWarnings = FALSE)
st <- read_samples(ev("BULK_SAMPLES_TSV"))
quant <- tolower(ev("BULK_QUANT", "salmon"))
min_counts <- evn("BULK_MIN_COUNTS", 10)

# ---- counts per gene ----------------------------------------------------------------
if (quant == "salmon") {
  suppressPackageStartupMessages(library(tximport))
  files <- setNames(file.path(COUNTS_BULK, st$sample_id, "salmon", "quant.sf"), st$sample_id)
  stopifnot(all(file.exists(files)))
  tx2gene <- read.delim(file.path(ev("SALMON_INDEX"), "tx2gene.tsv"), header = FALSE, col.names = c("tx", "gene"))
  txi <- tximport(files, type = "salmon", tx2gene = tx2gene, countsFromAbundance = "lengthScaledTPM")
  counts <- txi$counts
  tpm <- txi$abundance
  write_tsv(as.data.frame(round(tpm, 3)), file.path(od, "tpm_by_sample.tsv"), rownames_as = "gene")
  rates <- vapply(st$sample_id, function(s) {
    j <- jsonlite::fromJSON(file.path(COUNTS_BULK, s, "salmon", "aux_info", "meta_info.json")); j$percent_mapped }, numeric(1))
  write_tsv(data.frame(sample_id = st$sample_id, percent_mapped = round(rates, 2)), file.path(od, "mapping_rates.tsv"))
} else {
  # STAR ReadsPerGene: column 2 unstranded, 3 forward, 4 reverse; pick by BULK_LIBTYPE
  col <- switch(ev("BULK_LIBTYPE", "A"), ISR = 4, SR = 4, ISF = 3, SF = 3, 2)
  counts <- sapply(st$sample_id, function(s) {
    t <- read.delim(file.path(COUNTS_BULK, s, "star", "ReadsPerGene.out.tab"), header = FALSE)
    t <- t[!grepl("^N_", t$V1), ]; setNames(t[[col]], t$V1) })
  counts <- as.matrix(counts)
}
write_tsv(as.data.frame(round(counts)), file.path(od, "counts_by_sample.tsv"), rownames_as = "gene")
msg(nrow(counts), "genes x", ncol(counts), "samples;", quant, "counts")

# ---- design and test (same helpers as 07) ---------------------------------------------
ds <- design_spec(st); f <- ds$factor; coldata <- ds$coldata[colnames(counts), , drop = FALSE]
design_ok <- check_design(coldata, f, min_reps = 2, label = "B04")
de <- run_de(counts, coldata, ds$formula, f, if (design_ok) ds$contrasts else list(), min_counts = min_counts)
msg("engine:", de$method)
vst_m <- de$vst
write_tsv(as.data.frame(round(vst_m, 4)), file.path(od, "vst_by_sample.tsv"), rownames_as = "gene")

safe_plot({
  v <- vst_m[order(apply(vst_m, 1, var), decreasing = TRUE)[1:min(500, nrow(vst_m))], ]
  pc <- prcomp(t(v)); pd <- data.frame(pc$x[, 1:2], coldata[rownames(pc$x), , drop = FALSE])
  ve <- round(100 * pc$sdev^2 / sum(pc$sdev^2), 1)
  save_plot(ggplot(pd, aes(PC1, PC2, colour = .data[[f]], label = sample_id)) + geom_point(size = 3) +
              geom_text(vjust = -1, size = 3) + theme_bw() +
              labs(x = paste0("PC1 (", ve[1], "%)"), y = paste0("PC2 (", ve[2], "%)"), title = "Bulk RNA-seq sample PCA"),
            file.path(od, "pca_samples.pdf"), w = 7, h = 6)
})

for (key in names(de$results)) {
  r <- de$results[[key]]
  write.table(cbind(gene = rownames(r), r), file.path(od, paste0("de_", key, ".tsv")), sep = "\t", quote = FALSE, row.names = FALSE)
  msg(key, ":", sum(r$padj < 0.05, na.rm = TRUE), "genes at padj<0.05")
}
if (length(de$results)) write_tsv(data.frame(contrast = names(de$results),
  n_sig_padj05 = vapply(de$results, function(r) sum(r$padj < 0.05, na.rm = TRUE), integer(1))),
  file.path(od, "de_summary.tsv")) else msg("DE skipped: not enough replicates per level")

saveRDS(list(results = de$results, vst = vst_m, counts = counts, coldata = coldata, method = de$method,
             design = ds[c("formula", "factor", "ref", "levels", "contrasts")]),
        file.path(BULK_DATA, "B04_dds.rds"))
msg("wrote", file.path(BULK_DATA, "B04_dds.rds"))
