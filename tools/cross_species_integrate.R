#!/usr/bin/env Rscript
# tools/cross_species_integrate.R - merge two finished runs (two populations,
# tissues, or close species whose gene ids can be matched) on shared genes
# and integrate with Harmony using the run as the batch variable.
# For distant species use SAMap (16) instead: here a gene is "shared" only
# when it has the same id in both matrices, or is mapped by an ortholog table.
# Usage (from scripts/, R env):
#   Rscript ../tools/cross_species_integrate.R <A_06_annotated.rds> <B_06_annotated.rds> <out_dir> [ortholog_A_to_B.tsv]
# The optional table has two columns: gene id in A, gene id in B (header row).
# Out: <out_dir>/cross_integrated.rds, umap_by_run.pdf, umap_by_celltype.pdf,
#      celltype_overlap.tsv (A celltype x B celltype co-clustering counts)
source("wf_common.R")
args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 3) stop("usage: cross_species_integrate.R <A.rds> <B.rds> <out_dir> [map.tsv]")
a <- readRDS(args[1]); b <- readRDS(args[2]); od <- args[3]; dir.create(od, showWarnings = FALSE, recursive = TRUE)
a$run <- "A"; b$run <- "B"
DefaultAssay(a) <- "RNA"; DefaultAssay(b) <- "RNA"
if (length(args) >= 4) {
  m <- read.delim(args[4], stringsAsFactors = FALSE); m <- m[!duplicated(m[[1]]) & !duplicated(m[[2]]), ]
  ca <- LayerData(a, layer = "counts"); keep <- rownames(ca) %in% m[[1]]
  ca <- ca[keep, ]; rownames(ca) <- m[[2]][match(rownames(ca), m[[1]])]
  a2 <- CreateSeuratObject(ca, meta.data = a@meta.data); a <- a2
}
shared <- intersect(rownames(a), rownames(b))
msg(length(shared), "shared genes")
if (length(shared) < 500) stop("fewer than 500 shared genes - use an ortholog map or SAMap")
a <- a[shared, ]; b <- b[shared, ]
a$celltype_run <- paste0("A:", a$celltype); b$celltype_run <- paste0("B:", b$celltype)
obj <- merge(a, b, add.cell.ids = c("A", "B"))
obj[["RNA"]] <- split(obj[["RNA"]], f = obj$run)
obj <- NormalizeData(obj) |> FindVariableFeatures(nfeatures = 2000) |> ScaleData() |> RunPCA(npcs = 50, verbose = FALSE)
obj <- IntegrateLayers(obj, method = HarmonyIntegration, orig.reduction = "pca", new.reduction = "harmony", verbose = FALSE)
obj <- JoinLayers(obj)
obj <- FindNeighbors(obj, reduction = "harmony", dims = 1:30) |> FindClusters(resolution = 0.5) |> RunUMAP(reduction = "harmony", dims = 1:30)
safe_plot(save_plot(DimPlot(obj, group.by = "run"), file.path(od, "umap_by_run.pdf")))
safe_plot(save_plot(DimPlot(obj, group.by = "celltype_run", label = TRUE, repel = TRUE) + NoLegend(), file.path(od, "umap_by_celltype.pdf"), w = 10, h = 9))
# which A cell types share joint clusters with which B cell types
ja <- table(obj$seurat_clusters[obj$run == "A"], obj$celltype[obj$run == "A"])
jb <- table(obj$seurat_clusters[obj$run == "B"], obj$celltype[obj$run == "B"])
cl <- intersect(rownames(ja), rownames(jb))
ov <- t(as.matrix(ja[cl, , drop = FALSE])) %*% as.matrix(jb[cl, , drop = FALSE])
write_tsv(as.data.frame.matrix(ov), file.path(od, "celltype_overlap.tsv"), rownames_as = "A_celltype")
saveRDS(obj, file.path(od, "cross_integrated.rds"))
msg("wrote", od)
