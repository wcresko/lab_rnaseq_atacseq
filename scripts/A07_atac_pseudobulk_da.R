# A07_atac_pseudobulk_da.R — differential accessibility between conditions,
# per cell type, on pseudobulk peak counts with DESeq2. Same design rules and
# reasoning as RNA step 07 (samples, not cells, are the replicates).
# In:  ${ATAC_DATA}/A06_annotated.rds   Out: ${ATAC_DATA}/A07_da.rds, ${ATAC_OUT}/A07_da/

source("wf_common.R"); source("wf_atac.R")
suppressPackageStartupMessages(library(DESeq2))
od  <- outdir("A07_da")
obj <- readRDS(file.path(DATA, "A06_annotated.rds"))
st  <- read_samples()
DefaultAssay(obj) <- "peaks"

coldata <- st |> distinct(sample_id, condition, replicate)
rownames(coldata) <- coldata$sample_id
coldata$condition <- factor(coldata$condition)
two_grp <- nlevels(coldata$condition) == 2 && all(table(coldata$condition) >= 2)

dash <- function(x) gsub("_", "-", x)
undash <- setNames(coldata$sample_id, dash(coldata$sample_id))
res_list <- list()

if (!two_grp) {
  msg("SKIPPING differential accessibility: need exactly 2 conditions with >=2 replicates each")
} else {
  agg <- AggregateExpression(obj, assays = "peaks", group.by = c("celltype", "sample"))$peaks
  ref <- levels(coldata$condition)[1]; alt <- levels(coldata$condition)[2]
  for (ct in unique(obj$celltype)) {
    pre  <- paste0("^", dash(ct), "_")
    cols <- grep(pre, colnames(agg), value = TRUE)
    sm   <- undash[sub(pre, "", cols)]
    cd   <- coldata[sm, , drop = FALSE]
    if (nlevels(droplevels(cd$condition)) < 2 || any(table(cd$condition) < 2)) {
      msg("skip", ct, "- not enough samples per condition"); next
    }
    m <- agg[, cols, drop = FALSE]; colnames(m) <- sm
    dds <- DESeqDataSetFromMatrix(round(m), cd, design = ~ condition)
    dds <- dds[rowSums(counts(dds)) >= 10, ]
    dds <- DESeq(dds, quiet = TRUE)
    r <- as.data.frame(results(dds, contrast = c("condition", alt, ref)))
    r <- r[order(r$padj), ]
    sig <- rownames(r)[!is.na(r$padj) & r$padj < 0.05]
    if (length(sig) > 0) {
      cf <- ClosestFeature(obj, regions = sig)
      r$closest_gene <- cf$gene_name[match(rownames(r), cf$query_region)]
    }
    out <- file.path(od, paste0("da_", gsub("[^A-Za-z0-9]", "_", ct), "_", alt, "_vs_", ref, ".tsv"))
    write.table(cbind(peak = rownames(r), r), out, sep = "\t", quote = FALSE, row.names = FALSE)
    res_list[[ct]] <- r
    msg(ct, ":", length(sig), "peaks at padj<0.05 ->", out)
  }
  summ <- data.frame(celltype = names(res_list), n_sig_padj05 = vapply(res_list,
            function(r) sum(r$padj < 0.05, na.rm = TRUE), integer(1)))
  write.table(summ, file.path(od, "da_summary.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
}

saveRDS(list(per_celltype = res_list, coldata = coldata), file.path(DATA, "A07_da.rds"))
msg("wrote", file.path(DATA, "A07_da.rds"))
