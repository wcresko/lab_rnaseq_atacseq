# B06_bulk_vs_pseudobulk.R - does the single-cell suspension represent the tissue?
# Compares each bulk library with the summed pseudobulk of its matching
# single-cell sample (sc_sample column of samples_bulk.tsv).
#
# In plain words:
#   Adding up every cell of a 10x sample should look like a bulk library from the
#   same tissue. Where it does not, the difference is what dissociation lost
#   (cell types that died or stuck together), ambient RNA, or cell calling. This
#   step gives that comparison a number per sample (correlation), a joint PCA,
#   and two gene lists: high in bulk but missing from the cells (dissociation-
#   sensitive) and the reverse (ambient or artefact). A reviewer's "does your
#   suspension represent the tissue?" is answered here.
#
# In:  ${BULK_DATA}/B04_dds.rds, ${DATA}/06_annotated.rds, samples_bulk.tsv (sc_sample)
# Out: ${BULK_DATA}/B06_compare.rds, ${BULK_OUT}/B06_compare/ (bulk_vs_pseudobulk.tsv,
#      scatter per sample, pca_bulk_and_pseudobulk.pdf, genes_lost_in_cells.tsv,
#      genes_only_in_cells.tsv, celltype_contribution.tsv)

source("wf_common.R")
BULK_DATA <- ev("BULK_DATA", file.path(WORK, "analysis", "bulk", "data"))
BULK_OUT  <- ev("BULK_OUT",  file.path(WORK, "analysis", "bulk", "output"))
od <- file.path(BULK_OUT, "B06_compare"); dir.create(od, recursive = TRUE, showWarnings = FALSE)
st <- read_samples(ev("BULK_SAMPLES_TSV"))
if (!"sc_sample" %in% names(st) || all(!nzchar(st$sc_sample) | is.na(st$sc_sample))) {
  msg("no sc_sample column filled in samples_bulk.tsv - nothing to compare"); saveRDS(NULL, file.path(BULK_DATA, "B06_compare.rds")); quit(save = "no")
}
b <- readRDS(file.path(BULK_DATA, "B04_dds.rds"))
obj <- readRDS(file.path(DATA, "06_annotated.rds"))
pairs <- st[nzchar(st$sc_sample) & !is.na(st$sc_sample) & st$sc_sample %in% unique(obj$sample), c("sample_id", "sc_sample")]
msg(nrow(pairs), "bulk/single-cell pairs")
if (!nrow(pairs)) { saveRDS(NULL, file.path(BULK_DATA, "B06_compare.rds")); quit(save = "no") }

dash <- function(x) gsub("_", "-", x)
pb <- AggregateExpression(obj, assays = "RNA", group.by = "sample")$RNA
colnames(pb) <- names(setNames(unique(obj$sample), dash(unique(obj$sample))))[match(colnames(pb), dash(unique(obj$sample)))]
genes <- intersect(rownames(pb), rownames(b$counts))
msg(length(genes), "genes shared between bulk and single-cell matrices")
cpm <- function(m) t(t(m) / colSums(m)) * 1e6
bulk_cpm <- cpm(b$counts[genes, pairs$sample_id, drop = FALSE]); pb_cpm <- cpm(as.matrix(pb[genes, pairs$sc_sample, drop = FALSE]))

rows <- list(); lost <- list(); only <- list()
for (i in seq_len(nrow(pairs))) {
  x <- log2(bulk_cpm[, i] + 1); y <- log2(pb_cpm[, i] + 1)
  expr <- x > 1 | y > 1
  rows[[i]] <- data.frame(bulk = pairs$sample_id[i], sc = pairs$sc_sample[i],
                          pearson_log2cpm = round(cor(x[expr], y[expr]), 3), spearman = round(cor(x[expr], y[expr], method = "spearman"), 3),
                          genes_compared = sum(expr),
                          genes_bulk_only = sum(x > 3 & y < 0.5), genes_cells_only = sum(y > 3 & x < 0.5))
  lost[[i]] <- data.frame(sample = pairs$sample_id[i], gene = names(x)[x > 3 & y < 0.5], bulk_log2cpm = round(x[x > 3 & y < 0.5], 2), pb_log2cpm = round(y[x > 3 & y < 0.5], 2))
  only[[i]] <- data.frame(sample = pairs$sample_id[i], gene = names(x)[y > 3 & x < 0.5], bulk_log2cpm = round(x[y > 3 & x < 0.5], 2), pb_log2cpm = round(y[y > 3 & x < 0.5], 2))
  safe_plot(save_plot(ggplot(data.frame(x, y), aes(x, y)) + geom_point(size = 0.3, alpha = 0.4) + geom_abline(linetype = 2, colour = "red") +
                        theme_bw() + labs(x = "bulk log2 CPM", y = "summed single-cell log2 CPM",
                                          title = paste(pairs$sample_id[i], "vs", pairs$sc_sample[i], "r =", rows[[i]]$pearson_log2cpm)),
                      file.path(od, paste0("scatter_", pairs$sample_id[i], ".pdf")), w = 6, h = 6))
}
summ <- bind_rows(rows); write_tsv(summ, file.path(od, "bulk_vs_pseudobulk.tsv")); print(summ)
if (nrow(bind_rows(lost))) write_tsv(bind_rows(lost), file.path(od, "genes_lost_in_cells.tsv"))
if (nrow(bind_rows(only))) write_tsv(bind_rows(only), file.path(od, "genes_only_in_cells.tsv"))
# which cell types do the "lost" genes come from, where any cells express them
if (nrow(bind_rows(lost))) safe_plot({
  lg <- unique(bind_rows(lost)$gene)
  ct <- AggregateExpression(obj, assays = "RNA", group.by = "celltype")$RNA
  ct <- cpm(as.matrix(ct)); ct <- ct[intersect(lg, rownames(ct)), , drop = FALSE]
  if (nrow(ct)) write_tsv(as.data.frame(round(ct, 2)), file.path(od, "celltype_contribution_lost_genes.tsv"), rownames_as = "gene")
})
# joint PCA
safe_plot({
  m <- cbind(log2(bulk_cpm + 1), log2(pb_cpm + 1)); colnames(m) <- c(paste0("bulk:", pairs$sample_id), paste0("cells:", pairs$sc_sample))
  m <- m[order(apply(m, 1, var), decreasing = TRUE)[1:min(1000, nrow(m))], ]
  pc <- prcomp(t(m)); pd <- data.frame(pc$x[, 1:2], assay = sub(":.*", "", rownames(pc$x)), sample = sub(".*:", "", rownames(pc$x)))
  save_plot(ggplot(pd, aes(PC1, PC2, colour = assay, label = sample)) + geom_point(size = 3) + geom_text(vjust = -1, size = 3) + theme_bw() +
              ggtitle("Bulk and summed single-cell libraries, joint PCA"), file.path(od, "pca_bulk_and_pseudobulk.pdf"), w = 7, h = 6)
})
saveRDS(list(summary = summ, pairs = pairs, genes = genes), file.path(BULK_DATA, "B06_compare.rds"))
msg("wrote", file.path(BULK_DATA, "B06_compare.rds"))
