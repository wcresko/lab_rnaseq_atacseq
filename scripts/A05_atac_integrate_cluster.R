# A05_atac_integrate_cluster.R — TF-IDF normalization, LSI, Harmony across
# samples, clustering, UMAP. (Workshop Module 16.)
# In:  ${ATAC_DATA}/A04_dedoub.rds   Out: ${ATAC_DATA}/A05_integrated.rds, ${ATAC_OUT}/A05_cluster/

source("wf_common.R"); source("wf_atac.R")
suppressPackageStartupMessages(library(harmony))
od  <- outdir("A05_cluster")
obj <- readRDS(file.path(DATA, "A04_dedoub.rds"))
n_lsi <- evn("ATAC_N_LSI", 30); res <- evn("ATAC_CLUSTER_RES", 0.5)

# TF-IDF: weight each peak by how specific it is, normalise for depth.
obj <- RunTFIDF(obj)
obj <- FindTopFeatures(obj, min.cutoff = "q5")
obj <- RunSVD(obj, n = max(n_lsi, 30))

# LSI component 1 usually tracks sequencing depth, not biology. Check, then drop it.
dc <- DepthCor(obj)
save_plot(dc, file.path(od, "lsi_depth_correlation.pdf"), w = 8, h = 5)
dims <- 2:n_lsi

obj <- RunHarmony(obj, group.by.vars = "sample", reduction.use = "lsi",
                  dims.use = dims, assay.use = "peaks", project.dim = FALSE)
hd <- 1:(length(dims))
obj <- FindNeighbors(obj, reduction = "harmony", dims = hd)
obj <- FindClusters(obj, resolution = res, algorithm = 3)   # SLM, as in Signac vignettes
obj <- RunUMAP(obj, reduction = "harmony", dims = hd)

save_plot(DimPlot(obj, label = TRUE) + NoLegend(), file.path(od, "umap_clusters.pdf"))
save_plot(DimPlot(obj, group.by = "sample"),    file.path(od, "umap_by_sample.pdf"))
save_plot(DimPlot(obj, group.by = "condition"), file.path(od, "umap_by_condition.pdf"))
save_plot(FeaturePlot(obj, c("nCount_peaks", "TSS.enrichment")), file.path(od, "umap_qc.pdf"), w = 12, h = 5)

msg("clusters:", length(levels(obj)), "at resolution", res)
saveRDS(obj, file.path(DATA, "A05_integrated.rds"))
msg("wrote", file.path(DATA, "A05_integrated.rds"))
