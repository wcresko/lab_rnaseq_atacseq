# 05_integrate_cluster.R — normalize, Harmony integration across samples,
# cluster, UMAP. (Workshop Modules 05 + 02.)
# In:  ${DATA}/04_merged_dedoub.rds (QC'd + doublet-handled)
# Out: ${DATA}/05_integrated.rds, plots in ${OUT}/05_cluster/

source("wf_common.R")
od  <- outdir("05_cluster")
obj <- readRDS(file.path(DATA, "04_merged_dedoub.rds"))

n_pcs <- evn("N_PCS", 30)
res   <- evn("CLUSTER_RES", 0.5)

# Seurat v5: merged objects keep per-sample layers, which is exactly what
# IntegrateLayers wants.
obj <- NormalizeData(obj)
obj <- FindVariableFeatures(obj, nfeatures = 2000)
obj <- ScaleData(obj)
obj <- RunPCA(obj, npcs = max(n_pcs, 50))
save_plot(ElbowPlot(obj, ndims = 50), file.path(od, "pca_elbow.pdf"), w = 7, h = 5)

obj <- IntegrateLayers(obj, method = HarmonyIntegration,
                       orig.reduction = "pca", new.reduction = "harmony")
obj <- JoinLayers(obj)

obj <- FindNeighbors(obj, reduction = "harmony", dims = 1:n_pcs)
obj <- FindClusters(obj, resolution = res)
obj <- RunUMAP(obj, reduction = "harmony", dims = 1:n_pcs)

save_plot(DimPlot(obj, label = TRUE) + NoLegend(),
          file.path(od, "umap_clusters.pdf"))
save_plot(DimPlot(obj, group.by = "sample"),
          file.path(od, "umap_by_sample.pdf"))
save_plot(DimPlot(obj, group.by = "condition"),
          file.path(od, "umap_by_condition.pdf"))
save_plot(DimPlot(obj, split.by = "condition", label = TRUE) + NoLegend(),
          file.path(od, "umap_split_condition.pdf"), w = 14, h = 6)

msg("clusters:", length(levels(obj)), "at resolution", res)
saveRDS(obj, file.path(DATA, "05_integrated.rds"))
msg("wrote", file.path(DATA, "05_integrated.rds"))
