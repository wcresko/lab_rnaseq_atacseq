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
  # strandedness as salmon inferred it, per sample; a library whose reads do not fit the
  # declared BULK_LIBTYPE (or disagree between samples) is a sample-sheet or prep problem
  sd <- bind_rows(lapply(st$sample_id, function(s) {
    j <- jsonlite::fromJSON(file.path(COUNTS_BULK, s, "salmon", "lib_format_counts.json"))
    data.frame(sample_id = s, declared = ev("BULK_LIBTYPE", "A"), expected_format = j$expected_format,
               compatible_fragment_ratio = round(j$compatible_fragment_ratio, 4), strand_mapping_bias = round(j$strand_mapping_bias, 4)) }))
  write_tsv(sd, file.path(od, "strandedness.tsv")); print(sd, row.names = FALSE)
  min_ok <- evn("BULK_MIN_COMPATIBLE", 0.8)
  if (evn("BULK_STRAND_CHECK", 1) == 1) {
    if (length(unique(sd$expected_format)) > 1) stop("samples disagree on strandedness (", paste(unique(sd$expected_format), collapse = ", "), "): check the sample sheet and library prep (set BULK_STRAND_CHECK=0 to override)")
    if (any(sd$compatible_fragment_ratio < min_ok)) stop("compatible_fragment_ratio below BULK_MIN_COMPATIBLE=", min_ok, " for ", paste(sd$sample_id[sd$compatible_fragment_ratio < min_ok], collapse = ", "),
                                                           ": BULK_LIBTYPE=", ev("BULK_LIBTYPE", "A"), " does not describe this library (salmon says ", sd$expected_format[1], ")")
  }
} else {
  # STAR ReadsPerGene: column 2 unstranded, 3 forward, 4 reverse; pick by BULK_LIBTYPE
  col <- switch(ev("BULK_LIBTYPE", "A"), ISR = 4, SR = 4, ISF = 3, SF = 3, 2)
  counts <- sapply(st$sample_id, function(s) {
    t <- read.delim(file.path(COUNTS_BULK, s, "star", "ReadsPerGene.out.tab"), header = FALSE)
    t <- t[!grepl("^N_", t$V1), ]; setNames(t[[col]], t$V1) })
  counts <- as.matrix(counts)
  # strandedness from the three ReadsPerGene columns (unstranded / forward / reverse) and RSeQC when present
  sd <- bind_rows(lapply(st$sample_id, function(s) {
    t <- read.delim(file.path(COUNTS_BULK, s, "star", "ReadsPerGene.out.tab"), header = FALSE); t <- t[!grepl("^N_", t$V1), ]
    fw <- sum(t$V3); rv <- sum(t$V4); ratio <- max(fw, rv) / max(1, fw + rv)
    ie <- file.path(COUNTS_BULK, s, "star", "infer_experiment.txt")
    data.frame(sample_id = s, declared = ev("BULK_LIBTYPE", "A"), expected_format = if (ratio < 0.65) "U" else if (fw > rv) "SF" else "SR",
               compatible_fragment_ratio = round(ratio, 4), rseqc = if (file.exists(ie)) paste(grep("Fraction", readLines(ie), value = TRUE), collapse = "; ") else "") }))
  write_tsv(sd, file.path(od, "strandedness.tsv")); print(sd, row.names = FALSE)
  if (evn("BULK_STRAND_CHECK", 1) == 1 && length(unique(sd$expected_format)) > 1)
    stop("samples disagree on strandedness (", paste(unique(sd$expected_format), collapse = ", "), "): check the sample sheet and library prep (set BULK_STRAND_CHECK=0 to override)")
  if (evn("BULK_STRAND_CHECK", 1) == 1 && ev("BULK_LIBTYPE", "A") != "A" && !all(sd$expected_format == "U") && any(sd$expected_format != sub("^I", "", ev("BULK_LIBTYPE"))))
    stop("BULK_LIBTYPE=", ev("BULK_LIBTYPE"), " but the counts say ", sd$expected_format[1], " (set BULK_STRAND_CHECK=0 to override)")
}
write_tsv(as.data.frame(round(counts)), file.path(od, "counts_by_sample.tsv"), rownames_as = "gene")
msg(nrow(counts), "genes x", ncol(counts), "samples;", quant, "counts")

# ---- design and test (same helpers as 07) ---------------------------------------------
ds <- design_spec(st); f <- ds$factor; coldata <- ds$coldata[colnames(counts), , drop = FALSE]
design_ok <- check_design(coldata, f, min_reps = 2, label = "B04")
batch_cols <- check_batches(coldata, f)
de <- run_de(counts, coldata, ds$formula, f, if (design_ok) ds$contrasts else list(), min_counts = min_counts,
             interactions = if (design_ok) ds$interactions else list())
msg("engine:", de$method)
vst_m <- de$vst
write_tsv(as.data.frame(round(vst_m, 4)), file.path(od, "vst_by_sample.tsv"), rownames_as = "gene")
write_de_extras(de, od)
sex_check(vst_m, coldata, od)
ordination_permanova(counts, coldata, de$design, od, colour = f)

safe_plot({
  v <- vst_m[order(apply(vst_m, 1, var), decreasing = TRUE)[1:min(500, nrow(vst_m))], ]
  pc <- prcomp(t(v)); pd <- data.frame(pc$x[, 1:2], coldata[rownames(pc$x), , drop = FALSE])
  ve <- round(100 * pc$sdev^2 / sum(pc$sdev^2), 1)
  save_plot(ggplot(pd, aes(PC1, PC2, colour = .data[[f]], label = sample_id)) + geom_point(size = 3) +
              geom_text(vjust = -1, size = 3) + theme_bw() +
              labs(x = paste0("PC1 (", ve[1], "%)"), y = paste0("PC2 (", ve[2], "%)"), title = "Bulk RNA-seq sample PCA"),
            file.path(od, "pca_samples.pdf"), w = 7, h = 6)
  # the same PCA coloured by every batch column: a batch that separates samples is a problem
  for (b in intersect(c("prep_batch", "seq_batch", "batch", "sex"), names(pd))) if (length(unique(pd[[b]])) > 1)
    save_plot(ggplot(pd, aes(PC1, PC2, colour = factor(.data[[b]]), shape = .data[[f]], label = sample_id)) + geom_point(size = 3) +
                geom_text(vjust = -1, size = 3) + theme_bw() + labs(colour = b, x = paste0("PC1 (", ve[1], "%)"), y = paste0("PC2 (", ve[2], "%)"), title = paste("Sample PCA coloured by", b)),
              file.path(od, paste0("pca_samples_by_", b, ".pdf")), w = 7, h = 6)
})

for (key in names(de$results)) {
  r <- de$results[[key]]
  write.table(cbind(gene = rownames(r), r), file.path(od, paste0("de_", key, ".tsv")), sep = "\t", quote = FALSE, row.names = FALSE)
  msg(key, ":", sum(r$padj < ALPHA, na.rm = TRUE), "genes at padj <", ALPHA)
}
if (length(de$results)) write_tsv(data.frame(contrast = names(de$results), alpha = ALPHA,
  n_sig = vapply(de$results, function(r) sum(r$padj < ALPHA, na.rm = TRUE), integer(1))),
  file.path(od, "de_summary.tsv")) else msg("DE skipped: not enough replicates per level")
# sex-biased genes: the sex column tested on its own (Small et al. 2017 found 703 in stickleback gut)
if (design_ok && "sex" %in% names(coldata) && !"sex" %in% all.vars(ds$formula) && length(unique(coldata$sex)) == 2 && all(table(coldata$sex) >= 2)) safe_plot({
  cds <- coldata; cds$sex <- factor(cds$sex); lv <- levels(cds$sex)
  sx <- run_de(counts, cds, update(ds$formula, ~ . + sex), "sex", list(c(lv[2], lv[1])))
  r <- sx$results[[1]]; write.table(cbind(gene = rownames(r), r), file.path(od, paste0("sex_biased_", lv[2], "_vs_", lv[1], ".tsv")), sep = "\t", quote = FALSE, row.names = FALSE)
  msg("sex-biased genes (", lv[2], "vs", lv[1], "):", sum(r$padj < ALPHA, na.rm = TRUE), "at padj <", ALPHA)
})

saveRDS(list(results = de$results, interactions = de$interactions, vst = vst_m, counts = counts, coldata = coldata, method = de$method,
             alpha = ALPHA, filter = de$filter, block = de$block, design = ds[c("formula", "factor", "ref", "levels", "contrasts", "interactions")]),
        file.path(BULK_DATA, "B04_dds.rds"))
msg("wrote", file.path(BULK_DATA, "B04_dds.rds"))
