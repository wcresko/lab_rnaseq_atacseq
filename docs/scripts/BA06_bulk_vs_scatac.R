# BA06_bulk_vs_scatac.R - do the bulk ATAC peaks agree with the single-cell ATAC
# peaks, and which cell types carry the peaks that change in bulk?
#
# In plain words:
#   Bulk ATAC sees the whole tissue at once; scATAC sees it cell type by cell
#   type. Overlapping the two answers two questions: did the single-cell library
#   capture the regions the bulk assay sees (coverage), and, for each peak that
#   changed between conditions in bulk, which cell types have it open (so the
#   bulk change can be attributed to a cell type, or to a composition change).
#
# In:  ${BATAC_DATA}/BA04_da.rds, ${ATAC_DATA}/A06_annotated.rds (or A05_integrated.rds)
# Out: ${BATAC_DATA}/BA06_compare.rds, ${BATAC_OUT}/BA06_compare/ (overlap_summary.tsv,
#      da_peaks_by_celltype.tsv, heatmap_da_peaks_by_celltype.pdf)

source("wf_common.R"); source("wf_atac.R")
suppressPackageStartupMessages({ library(GenomicRanges); library(Signac) })
BATAC_DATA <- ev("BATAC_DATA", file.path(WORK, "analysis", "bulk_atac", "data"))
BATAC_OUT  <- ev("BATAC_OUT",  file.path(WORK, "analysis", "bulk_atac", "output"))
od <- file.path(BATAC_OUT, "BA06_compare"); dir.create(od, recursive = TRUE, showWarnings = FALSE)
da <- readRDS(file.path(BATAC_DATA, "BA04_da.rds"))
ATAC_DATA <- ev("ATAC_DATA", file.path(WORK, "analysis", "atac", "data"))
sc_file <- if (file.exists(file.path(ATAC_DATA, "A06_annotated.rds"))) file.path(ATAC_DATA, "A06_annotated.rds") else file.path(ATAC_DATA, "A05_integrated.rds")
stopifnot("no scATAC object (run the A track first: A05_integrated.rds or A06_annotated.rds)" = file.exists(sc_file))
obj <- readRDS(sc_file); DefaultAssay(obj) <- if ("macs3" %in% Assays(obj)) "macs3" else "peaks"
grp <- if ("celltype" %in% colnames(obj@meta.data)) "celltype" else "seurat_clusters"
sc_gr <- granges(obj)
peaks <- rownames(da$counts)
bk_gr <- GRanges(sub(":.*", "", peaks), IRanges(as.integer(sub(".*:(\\d+)-.*", "\\1", peaks)) + 1, as.integer(sub(".*-", "", peaks)))); names(bk_gr) <- peaks
ov <- findOverlaps(bk_gr, sc_gr)
summ <- data.frame(bulk_peaks = length(bk_gr), sc_peaks = length(sc_gr),
                   bulk_in_sc = length(unique(queryHits(ov))), sc_in_bulk = length(unique(subjectHits(ov))),
                   frac_bulk_in_sc = round(length(unique(queryHits(ov))) / length(bk_gr), 3), frac_sc_in_bulk = round(length(unique(subjectHits(ov))) / length(sc_gr), 3),
                   sc_object = basename(sc_file), sc_group = grp)
write_tsv(summ, file.path(od, "overlap_summary.tsv")); print(summ)
# which cell types carry each bulk DA peak: fraction of cells per group with a fragment in the overlapping sc peak
pg <- NULL
safe_plot({
  m <- LayerData(obj, layer = "counts") > 0
  frac <- sapply(split(colnames(obj), obj@meta.data[[grp]]), function(cells) Matrix::rowMeans(m[, cells, drop = FALSE]))
  rows <- list()
  for (key in names(da$results)) {
    r <- da$results[[key]]; sig <- rownames(r)[!is.na(r$padj) & r$padj < ALPHA]
    h <- ov[queryHits(ov) %in% match(sig, names(bk_gr))]
    if (!length(h)) next
    f <- frac[subjectHits(h), , drop = FALSE]
    rows[[key]] <- data.frame(contrast = key, bulk_peak = names(bk_gr)[queryHits(h)], log2FoldChange = r[names(bk_gr)[queryHits(h)], "log2FoldChange"],
                              sc_peak = rownames(obj)[subjectHits(h)], round(f, 3), check.names = FALSE)
  }
  if (length(rows)) {
    pg <- bind_rows(rows); write_tsv(pg, file.path(od, "da_peaks_by_celltype.tsv"))
    ag <- pg |> dplyr::group_by(contrast, direction = ifelse(log2FoldChange > 0, "up", "down")) |>
      dplyr::summarise(dplyr::across(dplyr::all_of(colnames(frac)), mean), .groups = "drop")
    write_tsv(ag, file.path(od, "da_peaks_mean_accessibility_by_celltype.tsv"))
    mat <- as.matrix(ag[, colnames(frac)]); rownames(mat) <- paste(ag$contrast, ag$direction)
    pdf(file.path(od, "heatmap_da_peaks_by_celltype.pdf"), width = 10, height = 6); heatmap(mat, scale = "none", margins = c(10, 12), main = "Mean fraction of cells with the bulk DA peak open"); dev.off()
  }
})
saveRDS(list(summary = summ, by_celltype = pg), file.path(BATAC_DATA, "BA06_compare.rds")); msg("wrote", file.path(BATAC_DATA, "BA06_compare.rds"))
