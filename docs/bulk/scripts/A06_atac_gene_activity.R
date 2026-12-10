# A06_atac_gene_activity.R — gene-activity scores, cluster markers (peaks and
# gene activity), and cell-type labels. (Workshop Module 16.)
#
# In plain words:
#   Makes ATAC clusters readable: sums fragments over each gene as a stand-in
#   for expression (gene activity), finds the genes and peaks that mark each
#   cluster, and attaches your cell-type names.
#
# In:  ${ATAC_DATA}/A05_integrated.rds (+ optional ATAC_CELLTYPE_MAP)
# Out: ${ATAC_DATA}/A06_annotated.rds, tables + plots in ${ATAC_OUT}/A06_markers/

source("wf_common.R"); source("wf_atac.R")
od  <- outdir("A06_markers")
obj <- readRDS(file.path(DATA, "A05_integrated.rds"))

# Gene activity: fragments over each gene body + 2 kb upstream, an RNA-like
# proxy used for annotation and for the join with the RNA track (J01).
ga <- GeneActivity(obj)
obj[["ACTIVITY"]] <- CreateAssayObject(counts = ga)
obj <- NormalizeData(obj, assay = "ACTIVITY", normalization.method = "LogNormalize",
                     scale.factor = median(obj$nCount_ACTIVITY))

# Markers on gene activity (fast, interpretable) ...
DefaultAssay(obj) <- "ACTIVITY"
gm <- FindAllMarkers(obj, only.pos = TRUE, min.pct = 0.1, logfc.threshold = 0.25)
write.table(gm, file.path(od, "gene_activity_markers.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
top <- gm |> group_by(cluster) |> slice_max(avg_log2FC, n = 20) |> ungroup()
write.table(top, file.path(od, "gene_activity_top20_per_cluster.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
top3 <- gm |> group_by(cluster) |> slice_max(avg_log2FC, n = 3) |> ungroup()
safe_plot(save_plot(DotPlot(obj, features = unique(top3$gene)) + RotatedAxis(),
                    file.path(od, "dotplot_top3_gene_activity.pdf"), w = 16, h = 7))

# ... and differentially accessible peaks per cluster (logistic regression with
# depth as a covariate, the Signac recommendation), annotated with the nearest gene.
# Testing every peak with LR is very slow, so test the 25,000 most accessible
# peaks (edit n_test_peaks to change). Genome-wide differential accessibility
# between conditions is done properly in A07.
peak_assay <- if ("macs3" %in% Assays(obj)) "macs3" else "peaks"   # A05 ATAC_PEAKS=macs3
DefaultAssay(obj) <- peak_assay
n_test_peaks <- 25000
pc <- Matrix::rowSums(LayerData(obj, assay = peak_assay, layer = "counts"))
test_peaks <- names(sort(pc, decreasing = TRUE))[seq_len(min(n_test_peaks, length(pc)))]
pm <- FindAllMarkers(obj, features = test_peaks, only.pos = TRUE, min.pct = 0.05,
                     test.use = "LR", latent.vars = "nCount_peaks")
if (nrow(pm) > 0) {
  cf <- ClosestFeature(obj, regions = unique(pm$gene))
  pm$closest_gene <- cf$gene_name[match(pm$gene, cf$query_region)]
  pm$distance     <- cf$distance[match(pm$gene, cf$query_region)]
}
write.table(pm, file.path(od, "peak_markers.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

# Labels: map (cluster<TAB>celltype, header row) if given, else C0..Cn.
map_file <- ev("ATAC_CELLTYPE_MAP")
if (nzchar(map_file) && file.exists(map_file)) {
  cmap <- read.delim(map_file, header = TRUE, stringsAsFactors = FALSE)
  lookup <- setNames(cmap[[2]], as.character(cmap[[1]]))
  obj$celltype <- unname(lookup[as.character(Idents(obj))])
  obj$celltype[is.na(obj$celltype)] <- paste0("C", as.character(Idents(obj))[is.na(obj$celltype)])
  msg("applied cell-type map:", map_file)
} else {
  obj$celltype <- paste0("C", as.character(Idents(obj)))
  msg("no ATAC_CELLTYPE_MAP set - using cluster labels C0..Cn as celltype")
}
save_plot(DimPlot(obj, group.by = "celltype", label = TRUE) + NoLegend(),
          file.path(od, "umap_celltype.pdf"))

saveRDS(obj, file.path(DATA, "A06_annotated.rds"))
msg("wrote", file.path(DATA, "A06_annotated.rds"))
