#!/usr/bin/env Rscript
# tools/subcluster.R - re-cluster one cell type (or cluster) on its own.
# A coarse cluster often hides sub-states that only separate once the other
# cells are removed and the variable genes are re-chosen.
# Usage (inside the R env, from scripts/ so wf_common.R is found):
#   Rscript ../tools/subcluster.R <celltype or cluster id> [resolution] [n_pcs]
# In:  ${DATA}/06_annotated.rds   Out: ${OUT}/sub_<label>/ (umap, markers,
#      sub_clusters.tsv with cell -> subcluster) and ${DATA}/sub_<label>.rds
source("wf_common.R")
args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 1) stop("usage: subcluster.R <celltype|cluster> [res] [npcs]")
label <- args[1]; res <- if (length(args) > 1) as.numeric(args[2]) else 0.5
npcs <- if (length(args) > 2) as.integer(args[3]) else 20
obj <- readRDS(file.path(DATA, "06_annotated.rds"))
sel <- obj$celltype == label | as.character(obj$seurat_clusters) == label
if (sum(sel) < 50) stop("only ", sum(sel), " cells match '", label, "'")
sub <- obj[, sel]; msg(ncol(sub), "cells in", label)
tag <- gsub("[^A-Za-z0-9]", "_", label); od <- outdir(paste0("sub_", tag))
DefaultAssay(sub) <- "RNA"
sub <- FindVariableFeatures(sub, nfeatures = 2000) |> ScaleData() |> RunPCA(npcs = max(npcs, 30), verbose = FALSE)
if (length(unique(sub$sample)) > 1) {
  sub[["RNA"]] <- split(sub[["RNA"]], f = sub$sample)
  sub <- IntegrateLayers(sub, method = HarmonyIntegration, orig.reduction = "pca",
                         new.reduction = "harmony", verbose = FALSE)
  sub <- JoinLayers(sub); red <- "harmony"
} else red <- "pca"
sub <- FindNeighbors(sub, reduction = red, dims = 1:npcs) |> FindClusters(resolution = res) |>
  RunUMAP(reduction = red, dims = 1:npcs)
sub$subcluster <- paste0(tag, ".", sub$seurat_clusters)
safe_plot(save_plot(DimPlot(sub, group.by = "subcluster", label = TRUE) + NoLegend(), file.path(od, "umap_subclusters.pdf")))
safe_plot(save_plot(DimPlot(sub, group.by = "sample"), file.path(od, "umap_by_sample.pdf")))
mk <- FindAllMarkers(sub, only.pos = TRUE, min.pct = 0.25, logfc.threshold = 0.25)
write_tsv(mk |> group_by(cluster) |> slice_max(avg_log2FC, n = 20) |> ungroup(), file.path(od, "markers_top20.tsv"))
write_tsv(data.frame(cell = colnames(sub), subcluster = sub$subcluster, sample = sub$sample), file.path(od, "sub_clusters.tsv"))
saveRDS(sub, file.path(DATA, paste0("sub_", tag, ".rds")))
msg(length(unique(sub$subcluster)), "subclusters; to adopt them, add rows to the annotation log and rerun 06 with CELLTYPE_MAP")
