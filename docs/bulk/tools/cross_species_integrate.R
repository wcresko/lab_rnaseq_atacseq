#!/usr/bin/env Rscript
# tools/cross_species_integrate.R - one object from N finished runs (species,
# populations or tissues) on shared gene ids, for the cross-species steps
# (17 cross-species DE, WGCNA_BY, CYTOTRACE_BY, conserved markers).
#
# In plain words:
#   Puts two or more annotated runs into one embedding so that the same cell
#   type from each species lands in the same joint cluster. Genes must share
#   ids: run tools/rename_matrix.R on each object first (to zebrafish names
#   through 1:1 orthologs, as the 2026 paper did), or pass a two-column map for
#   a pair. Equal downsampling, SCT + CCA anchors and a PC sweep reproduce the
#   paper's settings; Harmony is the fast default.
#
# Usage (from scripts/, R env):
#   Rscript ../tools/cross_species_integrate.R <out_dir> name1=A.rds name2=B.rds [name3=C.rds ...] [options]
#   options: --method harmony|cca|rpca   (default harmony)
#            --norm lognorm|sct           (default lognorm; the papers: sct + cca)
#            --downsample-equal           same number of cells per object (the smallest; papers: 5,469)
#            --max-cells N                cap per object after downsampling
#            --pcs 30  --res 0.5  --pc-sweep 11,20,30,40,50
#            --expected-clusters K        warn when the joint clustering is far from K
#            --map A_to_B.tsv             (two objects only) gene id map, header row
# Out: <out_dir>/cross_integrated.rds (metadata: species, celltype_species, joint_celltype),
#      umap_by_species.pdf, umap_by_celltype.pdf, celltype_overlap_<A>_x_<B>.tsv,
#      cells_per_cluster_by_species.tsv, pc_sweep.tsv, settings_used.txt
source("wf_common.R")
a <- commandArgs(trailingOnly = TRUE); if (length(a) < 3) stop("usage: cross_species_integrate.R <out_dir> name=A.rds name=B.rds ... [options]")
od <- a[1]; dir.create(od, showWarnings = FALSE, recursive = TRUE)
opt <- function(k, d) { i <- which(a == paste0("--", k)); if (length(i)) a[i + 1] else d }
flag <- function(k) any(a == paste0("--", k))
objs_arg <- grep("^[^-][^=]*=.+\\.rds$", a, value = TRUE); nm <- sub("=.*", "", objs_arg); fs <- sub(".*=", "", objs_arg)
method <- opt("method", "harmony"); norm <- opt("norm", "lognorm"); n_pcs <- as.integer(opt("pcs", 30)); res <- as.numeric(opt("res", 0.5))
pc_sweep <- opt("pc-sweep", ""); expK <- as.integer(opt("expected-clusters", NA)); max_cells <- as.integer(opt("max-cells", NA)); map_f <- opt("map", "")
objs <- lapply(seq_along(fs), function(i) { o <- JoinLayers(readRDS(fs[i])); DefaultAssay(o) <- "RNA"; o$species <- nm[i]
  o$celltype_species <- paste0(nm[i], ":", if ("celltype" %in% colnames(o@meta.data)) o$celltype else Idents(o)); o })
names(objs) <- nm
if (nzchar(map_f) && length(objs) == 2) {
  m <- read.delim(map_f, stringsAsFactors = FALSE); m <- m[!duplicated(m[[1]]) & !duplicated(m[[2]]), ]
  ca <- LayerData(objs[[1]], layer = "counts"); ca <- ca[rownames(ca) %in% m[[1]], ]; rownames(ca) <- m[[2]][match(rownames(ca), m[[1]])]
  objs[[1]] <- CreateSeuratObject(ca, meta.data = objs[[1]]@meta.data)
}
shared <- Reduce(intersect, lapply(objs, rownames)); msg(length(shared), "shared genes across", length(objs), "objects")
if (length(shared) < 500) stop("fewer than 500 shared genes - rename through orthologs first (tools/rename_matrix.R) or use SAMap")
objs <- lapply(objs, function(o) o[shared, ])
if (flag("downsample-equal")) { n <- min(sapply(objs, ncol)); if (!is.na(max_cells)) n <- min(n, max_cells)
  set.seed(SEED); objs <- lapply(objs, function(o) if (ncol(o) > n) o[, sample(colnames(o), n)] else o); msg("downsampled to", n, "cells per object")
} else if (!is.na(max_cells)) { set.seed(SEED); objs <- lapply(objs, function(o) if (ncol(o) > max_cells) o[, sample(colnames(o), max_cells)] else o) }
obj <- merge(objs[[1]], objs[-1], add.cell.ids = nm)
obj[["RNA"]] <- split(obj[["RNA"]], f = obj$species)
if (norm == "sct") { obj <- SCTransform(obj, vst.flavor = "v2", verbose = FALSE); obj <- RunPCA(obj, npcs = 50, verbose = FALSE)
} else { obj <- NormalizeData(obj) |> FindVariableFeatures(nfeatures = 2000) |> ScaleData() |> RunPCA(npcs = 50, verbose = FALSE) }
normm <- if (norm == "sct") "SCT" else "LogNormalize"
obj <- switch(method,
  harmony = IntegrateLayers(obj, method = HarmonyIntegration, orig.reduction = "pca", new.reduction = "harmony", normalization.method = normm, verbose = FALSE),
  cca = IntegrateLayers(obj, method = CCAIntegration, orig.reduction = "pca", new.reduction = "harmony", normalization.method = normm, verbose = FALSE),
  rpca = IntegrateLayers(obj, method = RPCAIntegration, orig.reduction = "pca", new.reduction = "harmony", normalization.method = normm, verbose = FALSE),
  stop("--method harmony|cca|rpca"))
if (norm != "sct") obj <- JoinLayers(obj)
if (nzchar(pc_sweep)) safe_plot({ rows <- list()
  for (k in as.integer(strsplit(pc_sweep, ",")[[1]])) { t2 <- FindClusters(FindNeighbors(obj, reduction = "harmony", dims = 1:k, verbose = FALSE), resolution = res, verbose = FALSE)
    tab <- table(Idents(t2), t2$species); rows[[as.character(k)]] <- data.frame(n_pcs = k, n_clusters = nrow(tab), clusters_with_all_species = sum(apply(tab > 0, 1, all))) }
  sw <- bind_rows(rows); write_tsv(sw, file.path(od, "pc_sweep.tsv")); print(sw) })
obj <- FindNeighbors(obj, reduction = "harmony", dims = 1:n_pcs) |> FindClusters(resolution = res) |> RunUMAP(reduction = "harmony", dims = 1:n_pcs)
obj$joint_celltype <- paste0("J", as.character(Idents(obj)))
if (!is.na(expK) && abs(length(levels(obj)) - expK) > expK * 0.3) msg("NOTE:", length(levels(obj)), "joint clusters vs", expK, "expected - adjust --res")
safe_plot(save_plot(DimPlot(obj, group.by = "species"), file.path(od, "umap_by_species.pdf")))
safe_plot(save_plot(DimPlot(obj, group.by = "celltype_species", label = TRUE, repel = TRUE) + NoLegend(), file.path(od, "umap_by_celltype.pdf"), w = 11, h = 10))
safe_plot(save_plot(DimPlot(obj, split.by = "species", label = TRUE) + NoLegend(), file.path(od, "umap_joint_clusters_split.pdf"), w = 6 * length(nm), h = 6))
tab <- as.data.frame.matrix(table(Idents(obj), obj$species)); write_tsv(tab, file.path(od, "cells_per_cluster_by_species.tsv"), rownames_as = "joint_cluster")
msg(sum(apply(tab > 0, 1, all)), "of", nrow(tab), "joint clusters contain every species")
for (i in seq_along(nm)) for (j in seq_along(nm)) if (i < j) {
  ja <- table(Idents(obj)[obj$species == nm[i]], obj$celltype_species[obj$species == nm[i]]); jb <- table(Idents(obj)[obj$species == nm[j]], obj$celltype_species[obj$species == nm[j]])
  cl <- intersect(rownames(ja), rownames(jb)); ov <- t(as.matrix(ja[cl, , drop = FALSE])) %*% as.matrix(jb[cl, , drop = FALSE])
  write_tsv(as.data.frame.matrix(ov), file.path(od, paste0("celltype_overlap_", nm[i], "_x_", nm[j], ".tsv")), rownames_as = paste0(nm[i], "_celltype")) }
writeLines(c(paste0("objects=", paste(nm, collapse = ",")), paste0("method=", method), paste0("norm=", norm), paste0("n_pcs=", n_pcs), paste0("res=", res),
             paste0("downsample_equal=", flag("downsample-equal")), paste0("cells=", ncol(obj)), paste0("shared_genes=", length(shared))), file.path(od, "settings_used.txt"))
saveRDS(obj, file.path(od, "cross_integrated.rds")); msg("wrote", file.path(od, "cross_integrated.rds"))
