# 07_pseudobulk_de.R — pseudobulk + DESeq2 per cell type. (Module 06.)
#
# In plain words:
#   Which genes change between conditions within a cell type? Counts are summed
#   per sample and cell type (pseudobulk) so that samples, not cells, are the
#   replicates, and DESeq2 does the test. This is the main statistical result of
#   most projects.
#
# In:  ${DATA}/06_annotated.rds
# Out: ${DATA}/07_dds.rds (list: per-celltype results + sample-level vst for
#      WGCNA), tables/plots in ${OUT}/07_de/
#
# Design comes from config.sh (see wf_common.R design_spec): DE_DESIGN, DE_FACTOR,
# DE_REFERENCE, DE_CONTRASTS. More than two groups, a batch term or paired samples
# all work; each tested level needs >= 2 samples (a warning is printed below 3).
# Pseudobulk QC: PB_MIN_CELLS drops cell type x sample aggregates built from too
# few cells; a sample-level PCA per cell type flags outlier samples; LFC_SHRINK=1
# adds apeglm-shrunken fold changes (log2FoldChange_shrunk) for ranking.

source("wf_common.R")
suppressPackageStartupMessages(library(DESeq2))
od  <- outdir("07_de")
obj <- readRDS(file.path(DATA, "06_annotated.rds"))
st  <- read_samples()
min_cells <- evn("PB_MIN_CELLS", 10)
do_shrink <- evn("LFC_SHRINK", 1) == 1 && has_pkg("apeglm")

ds <- design_spec(st)
coldata <- ds$coldata
f <- ds$factor
design_ok <- check_design(coldata, f, min_reps = 2, label = "07")

# NOTE: AggregateExpression converts "_" in group values to "-" in its column
# names; dash() mirrors that so we can map aggregated columns back to the real
# sample_ids from samples.tsv.
dash <- function(x) gsub("_", "-", x)
undash <- setNames(coldata$sample_id, dash(coldata$sample_id))

# ---- sample-level pseudobulk (always made: feeds WGCNA in 09) ----------
agg_s <- AggregateExpression(obj, assays = "RNA", group.by = "sample")$RNA
colnames(agg_s) <- undash[colnames(agg_s)]           # restore true sample_ids
agg_s <- agg_s[, coldata$sample_id, drop = FALSE]
dds_all <- DESeqDataSetFromMatrix(round(agg_s), coldata, design = ds$formula)
dds_all <- dds_all[rowSums(counts(dds_all)) >= 10, ]
vst_all <- assay(vst(dds_all, blind = TRUE))
write.table(as.data.frame(vst_all), file.path(od, "pseudobulk_vst_by_sample.tsv"),
            sep = "\t", quote = FALSE)
# sample-level PCA (all cells): do samples separate by the tested factor, or by something else?
safe_plot({
  pc <- prcomp(t(vst_all[order(apply(vst_all, 1, var), decreasing = TRUE)[1:min(500, nrow(vst_all))], ]))
  pd <- data.frame(pc$x[, 1:2], coldata[rownames(pc$x), , drop = FALSE])
  ve <- round(100 * pc$sdev^2 / sum(pc$sdev^2), 1)
  save_plot(ggplot(pd, aes(PC1, PC2, colour = .data[[f]], label = sample_id)) + geom_point(size = 3) +
              geom_text(vjust = -1, size = 3) + theme_bw() +
              labs(x = paste0("PC1 (", ve[1], "%)"), y = paste0("PC2 (", ve[2], "%)"),
                   title = "Sample-level pseudobulk PCA (all cells)"),
            file.path(od, "pseudobulk_pca_all_cells.pdf"), w = 7, h = 6)
})

# ---- per-celltype DE --------------------------------------------------------------
res_list <- list(); pca_rows <- list(); dropped <- list()
if (!design_ok) {
  msg("SKIPPING per-celltype DE: every level of", f, "needs >= 2 samples")
} else {
  agg <- AggregateExpression(obj, assays = "RNA",
                             group.by = c("celltype", "sample"))$RNA
  ncells <- table(obj$celltype, obj$sample)
  cts <- unique(obj$celltype)
  for (ct in cts) {
    pre  <- paste0("^", dash(ct), "_")                 # aggregated names are dashed
    cols <- grep(pre, colnames(agg), value = TRUE)
    sm   <- undash[sub(pre, "", cols)]                 # dashed sample -> true id
    # pseudobulk QC: drop aggregates with too few cells
    nc <- ncells[ct, sm]
    small <- sm[nc < min_cells]
    if (length(small)) {
      dropped[[ct]] <- data.frame(celltype = ct, sample = small, n_cells = as.integer(nc[small]))
      cols <- cols[!(sm %in% small)]; sm <- sm[!(sm %in% small)]
    }
    cd   <- coldata[sm, , drop = FALSE]
    if (nlevels(droplevels(cd[[f]])) < 2 || any(table(droplevels(cd[[f]])) < 2)) {
      msg("skip", ct, "- not enough samples per", f, "after PB_MIN_CELLS filter"); next
    }
    m <- agg[, cols, drop = FALSE]; colnames(m) <- sm
    cd[[f]] <- droplevels(cd[[f]])
    dds <- DESeqDataSetFromMatrix(round(m), cd, design = ds$formula)
    dds <- dds[rowSums(counts(dds)) >= 10, ]
    dds <- DESeq(dds, quiet = TRUE)
    # per-cell-type sample PCA
    safe_plot({
      v <- assay(vst(dds, blind = TRUE)); v <- v[order(apply(v, 1, var), decreasing = TRUE)[1:min(500, nrow(v))], ]
      pc <- prcomp(t(v)); pd <- data.frame(pc$x[, 1:2, drop = FALSE], cd[rownames(pc$x), , drop = FALSE])
      pca_rows[[ct]] <- cbind(celltype = ct, pd)
    })
    for (con in ds$contrasts) {
      alt <- con[1]; ref <- con[2]
      if (!all(c(alt, ref) %in% levels(cd[[f]]))) next
      r <- results(dds, contrast = c(f, alt, ref))
      if (do_shrink) safe_plot({
        coefn <- paste0(f, "_", alt, "_vs_", ref)
        if (coefn %in% resultsNames(dds)) {
          sh <- lfcShrink(dds, coef = coefn, type = "apeglm", quiet = TRUE)
          r$log2FoldChange_shrunk <- sh$log2FoldChange[match(rownames(r), rownames(sh))]
        } else if (alt != levels(cd[[f]])[1] || ref != levels(cd[[f]])[1]) {
          # contrast not against the reference level: relevel and refit
          dds2 <- dds; dds2[[f]] <- relevel(dds2[[f]], ref = ref); dds2 <- nbinomWaldTest(dds2, quiet = TRUE)
          sh <- lfcShrink(dds2, coef = paste0(f, "_", alt, "_vs_", ref), type = "apeglm", quiet = TRUE)
          r$log2FoldChange_shrunk <- sh$log2FoldChange[match(rownames(r), rownames(sh))]
        }
      })
      r <- as.data.frame(r[order(r$padj), ])
      key <- paste0(ct, "|", alt, "_vs_", ref)
      out <- file.path(od, paste0("de_", gsub("[^A-Za-z0-9]", "_", ct), "_", alt, "_vs_", ref, ".tsv"))
      write.table(cbind(gene = rownames(r), r), out, sep = "\t", quote = FALSE, row.names = FALSE)
      res_list[[key]] <- r
      msg(ct, alt, "vs", ref, ":", sum(r$padj < 0.05, na.rm = TRUE), "genes at padj<0.05 ->", out)
    }
  }
  summ <- data.frame(celltype = sub("\\|.*", "", names(res_list)),
                     contrast = sub(".*\\|", "", names(res_list)),
                     n_sig_padj05 = vapply(res_list, function(r)
                       sum(r$padj < 0.05, na.rm = TRUE), integer(1)))
  write_tsv(summ, file.path(od, "de_summary.tsv"))
  if (length(dropped)) write_tsv(bind_rows(dropped), file.path(od, "pseudobulk_dropped_small_samples.tsv"))
  if (length(pca_rows)) safe_plot({
    pd <- bind_rows(pca_rows)
    save_plot(ggplot(pd, aes(PC1, PC2, colour = .data[[f]], label = sample_id)) + geom_point(size = 2) +
                geom_text(vjust = -1, size = 2.5) + facet_wrap(~celltype, scales = "free") + theme_bw() +
                ggtitle("Pseudobulk sample PCA per cell type (look for one sample far from the rest)"),
              file.path(od, "pseudobulk_pca_per_celltype.pdf"), w = 14, h = 10)
  })
}

saveRDS(list(dds_all = dds_all, vst_all = vst_all, per_celltype = res_list,
             coldata = coldata, design = ds[c("formula", "factor", "ref", "levels", "contrasts")]),
        file.path(DATA, "07_dds.rds"))
msg("wrote", file.path(DATA, "07_dds.rds"))
