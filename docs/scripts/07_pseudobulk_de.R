# 07_pseudobulk_de.R — pseudobulk + DESeq2 per cell type. (Module 06.)
# In:  ${DATA}/06_annotated.rds
# Out: ${DATA}/07_dds.rds (list: per-celltype results + sample-level vst for
#      WGCNA), tables/plots in ${OUT}/07_de/

source("wf_common.R")
suppressPackageStartupMessages(library(DESeq2))
od  <- outdir("07_de")
obj <- readRDS(file.path(DATA, "06_annotated.rds"))
st  <- read_samples()

coldata <- st |> distinct(sample_id, condition, replicate)
rownames(coldata) <- coldata$sample_id
coldata$condition <- factor(coldata$condition)
two_grp <- nlevels(coldata$condition) == 2 &&
           all(table(coldata$condition) >= 2)

# NOTE: AggregateExpression converts "_" in group values to "-" in its column
# names; dash() mirrors that so we can map aggregated columns back to the real
# sample_ids from samples.tsv.
dash <- function(x) gsub("_", "-", x)
undash <- setNames(coldata$sample_id, dash(coldata$sample_id))

# ---- sample-level pseudobulk (always made: feeds WGCNA in 09) ----------
agg_s <- AggregateExpression(obj, assays = "RNA", group.by = "sample")$RNA
colnames(agg_s) <- undash[colnames(agg_s)]           # restore true sample_ids
agg_s <- agg_s[, coldata$sample_id, drop = FALSE]
dds_all <- DESeqDataSetFromMatrix(round(agg_s), coldata, design = ~ condition)
dds_all <- dds_all[rowSums(counts(dds_all)) >= 10, ]
vst_all <- assay(vst(dds_all, blind = TRUE))
write.table(as.data.frame(vst_all), file.path(od, "pseudobulk_vst_by_sample.tsv"),
            sep = "\t", quote = FALSE)

# ---- per-celltype DE: condition contrast within each cell type --------------
res_list <- list()
if (!two_grp) {
  msg("SKIPPING per-celltype DE: need exactly 2 conditions with >=2 replicates",
      "each (found:", paste(levels(coldata$condition), collapse = "/"), ")")
} else {
  agg <- AggregateExpression(obj, assays = "RNA",
                             group.by = c("celltype", "sample"))$RNA
  cts <- unique(obj$celltype)
  ref <- levels(coldata$condition)[1]
  alt <- levels(coldata$condition)[2]
  for (ct in cts) {
    pre  <- paste0("^", dash(ct), "_")                 # aggregated names are dashed
    cols <- grep(pre, colnames(agg), value = TRUE)
    sm   <- undash[sub(pre, "", cols)]                 # dashed sample -> true id
    cd   <- coldata[sm, , drop = FALSE]
    if (nlevels(droplevels(cd$condition)) < 2 || any(table(cd$condition) < 2)) {
      msg("skip", ct, "- not enough samples per condition"); next
    }
    m <- agg[, cols, drop = FALSE]; colnames(m) <- sm
    dds <- DESeqDataSetFromMatrix(round(m), cd, design = ~ condition)
    dds <- dds[rowSums(counts(dds)) >= 10, ]
    dds <- DESeq(dds, quiet = TRUE)
    r <- results(dds, contrast = c("condition", alt, ref))
    r <- as.data.frame(r[order(r$padj), ])
    out <- file.path(od, paste0("de_", gsub("[^A-Za-z0-9]", "_", ct),
                                "_", alt, "_vs_", ref, ".tsv"))
    write.table(cbind(gene = rownames(r), r), out, sep = "\t",
                quote = FALSE, row.names = FALSE)
    res_list[[ct]] <- r
    msg(ct, ":", sum(r$padj < 0.05, na.rm = TRUE), "genes at padj<0.05 ->", out)
  }
  summ <- data.frame(celltype = names(res_list),
                     n_sig_padj05 = vapply(res_list, function(r)
                       sum(r$padj < 0.05, na.rm = TRUE), integer(1)))
  write.table(summ, file.path(od, "de_summary.tsv"), sep = "\t",
              quote = FALSE, row.names = FALSE)
}

saveRDS(list(dds_all = dds_all, vst_all = vst_all, per_celltype = res_list,
             coldata = coldata),
        file.path(DATA, "07_dds.rds"))
msg("wrote", file.path(DATA, "07_dds.rds"))
