# A07_atac_pseudobulk_da.R — differential accessibility between conditions,
# per cell type, on pseudobulk peak counts with DESeq2. Same design rules and
# reasoning as RNA step 07 (samples, not cells, are the replicates).
#
# In plain words:
#   Which regions of the genome open or close between conditions within a cell
#   type? Same logic as RNA step 07 (sum per sample, DESeq2), applied to peaks
#   instead of genes.
#
# Design: DE_DESIGN / DE_FACTOR / DE_REFERENCE / DE_CONTRASTS from config.sh;
# PB_MIN_CELLS drops aggregates built from too few cells.
# In:  ${ATAC_DATA}/A06_annotated.rds   Out: ${ATAC_DATA}/A07_da.rds, ${ATAC_OUT}/A07_da/

source("wf_common.R"); source("wf_atac.R")
suppressPackageStartupMessages(library(DESeq2))
od  <- outdir("A07_da")
obj <- readRDS(file.path(DATA, "A06_annotated.rds"))
st  <- read_samples()
peak_assay <- if ("macs3" %in% Assays(obj)) "macs3" else "peaks"
DefaultAssay(obj) <- peak_assay
min_cells <- evn("PB_MIN_CELLS", 10)

ds <- design_spec(st); f <- ds$factor; coldata <- ds$coldata
design_ok <- check_design(coldata, f, min_reps = 2, label = "A07")
batch_cols <- check_batches(coldata, f)

dash <- function(x) gsub("_", "-", x)
undash <- setNames(coldata$sample_id, dash(coldata$sample_id))
res_list <- list(); dropped <- list()

if (!design_ok) {
  msg("SKIPPING differential accessibility: every level of", f, "needs >= 2 samples")
} else {
  agg <- AggregateExpression(obj, assays = peak_assay, group.by = c("celltype", "sample"))[[peak_assay]]
  ncells <- table(obj$celltype, obj$sample)
  for (ct in unique(obj$celltype)) {
    pre  <- paste0("^", dash(ct), "_")
    cols <- grep(pre, colnames(agg), value = TRUE)
    sm   <- undash[sub(pre, "", cols)]
    nc <- ncells[ct, sm]; small <- sm[nc < min_cells]
    if (length(small)) {
      dropped[[ct]] <- data.frame(celltype = ct, sample = small, n_cells = as.integer(nc[small]))
      cols <- cols[!(sm %in% small)]; sm <- sm[!(sm %in% small)]
    }
    cd   <- coldata[sm, , drop = FALSE]
    if (nlevels(droplevels(cd[[f]])) < 2 || any(table(droplevels(cd[[f]])) < 2)) {
      msg("skip", ct, "- not enough samples per", f); next
    }
    cd[[f]] <- droplevels(cd[[f]])
    m <- agg[, cols, drop = FALSE]; colnames(m) <- sm
    # the shared engine, DESeq2 fixed (peaks: no shrinkage); DE_FILTER/DE_BLOCK/DE_SVA apply
    cons <- Filter(function(con) all(con %in% levels(cd[[f]])), ds$contrasts)
    de <- run_de(m, cd, ds$formula, f, cons, method = "deseq2", shrink = FALSE)
    for (key0 in names(de$results)) {
      alt <- sub("_vs_.*", "", key0); ref <- sub(".*_vs_", "", key0)
      r <- de$results[[key0]]
      sig <- rownames(r)[!is.na(r$padj) & r$padj < ALPHA]
      if (length(sig) > 0) safe_plot({
        cf <- ClosestFeature(obj, regions = sig)
        r$closest_gene <- cf$gene_name[match(rownames(r), cf$query_region)]
        r$distance <- cf$distance[match(rownames(r), cf$query_region)]
      })
      key <- paste0(ct, "|", alt, "_vs_", ref)
      out <- file.path(od, paste0("da_", gsub("[^A-Za-z0-9]", "_", ct), "_", alt, "_vs_", ref, ".tsv"))
      write.table(cbind(peak = rownames(r), r), out, sep = "\t", quote = FALSE, row.names = FALSE)
      res_list[[key]] <- r
      msg(ct, alt, "vs", ref, ":", length(sig), "peaks at padj <", ALPHA, "->", out)
    }
  }
  summ <- data.frame(celltype = sub("\\|.*", "", names(res_list)),
                     contrast = sub(".*\\|", "", names(res_list)),
                     alpha = ALPHA,
                     n_sig = vapply(res_list, function(r) sum(r$padj < ALPHA, na.rm = TRUE), integer(1)))
  write_tsv(summ, file.path(od, "da_summary.tsv"))
  if (length(dropped)) write_tsv(bind_rows(dropped), file.path(od, "pseudobulk_dropped_small_samples.tsv"))
}

saveRDS(list(per_celltype = res_list, coldata = coldata, alpha = ALPHA,
             design = ds[c("formula", "factor", "ref", "levels", "contrasts")]),
        file.path(DATA, "A07_da.rds"))
msg("wrote", file.path(DATA, "A07_da.rds"))
