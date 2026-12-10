# 05_integrate_cluster.R — normalize, integrate across samples (Harmony by
# default; Seurat CCA/RPCA anchors or none), cluster, UMAP. (Workshop Modules 05 + 02.)
#
# In plain words:
#   Here the cells are organised: counts are normalised, the main axes of
#   variation are found (PCA), differences between samples that are technical
#   rather than biological are removed (Harmony), and cells are grouped into
#   clusters and laid out on a UMAP. The clusters are the units every later step
#   works with.
#
# In:  ${DATA}/04_merged_dedoub.rds (QC'd + doublet-handled)
# Out: ${DATA}/05_integrated.rds, plots in ${OUT}/05_cluster/
#
# Options (config.sh):
#   NORM_METHOD   lognorm (default) | sct (SCTransform v2; needs glmGamPoi) |
#                 scran (pooled size factors, Lun 2016; needs scran)
#   INTEGRATION_METHOD harmony (default) | cca | rpca (Seurat anchors, as in the
#                 lab's papers) | none (no correction; the metric is still reported)
#   INTEGRATION_GROUP  metadata column integrated over (default sample). A loud
#                 warning when it equals DE_FACTOR: integrating over the factor
#                 you test removes the effect you test.
#   PC_SWEEP      e.g. "10,20,30,50": clusters + mixing at each number of PCs
#                 (the papers swept 11-50 PCs)
#   N_VARIABLE    variable genes (default 2000)
#   HVG_METHOD    vst (Seurat default) | deviance (scry binomial deviance, Townes 2019;
#                 best for sparse non-model data) | pearson (sctransform residual variance)
#   SKETCH_N      > 0: Seurat v5 sketching. SKETCH_N representative cells (leverage score)
#                 carry the PCA, integration and clustering; every cell is projected back
#                 (ProjectIntegration/ProjectData). For atlases that do not fit in memory.
#   CC_GENES_TSV  phase<TAB>gene for this species (tools/make_cc_genes.R) -> S/G2M
#                 scores and a phase UMAP; CC_REGRESS=1 regresses them out
#   HARMONY_THETA Harmony diversity penalty (default 2)
#   INTEGRATION_METRIC=1  kNN sample-mixing entropy before/after Harmony (+ LISI
#                 when the lisi package is installed)
#   RES_SWEEP     resolutions for the clustering sweep (clustree + silhouette)
#   CLUSTER_RES   the resolution used downstream

source("wf_common.R")
od  <- outdir("05_cluster")
obj <- readRDS(file.path(DATA, "04_merged_dedoub.rds"))

n_pcs  <- evn("N_PCS", 30)
res    <- evn("CLUSTER_RES", 0.5)
n_var  <- evn("N_VARIABLE", 2000)
norm   <- tolower(ev("NORM_METHOD", "lognorm"))
theta  <- evn("HARMONY_THETA", 2)
cc_tsv <- ev("CC_GENES_TSV")
cc_reg <- evn("CC_REGRESS", 0) == 1
sweep  <- ev("RES_SWEEP", "0.2,0.4,0.6,0.8,1.0,1.2")
do_metric <- evn("INTEGRATION_METRIC", 1) == 1
int_method <- tolower(ev("INTEGRATION_METHOD", "harmony"))
int_group  <- ev("INTEGRATION_GROUP", "sample")
pc_sweep   <- ev("PC_SWEEP")
hvg_method <- tolower(ev("HVG_METHOD", "vst"))
sketch_n   <- evn("SKETCH_N", 0)
sketched   <- sketch_n > 0 && ncol(obj) > sketch_n && norm == "lognorm"
if (sketch_n > 0 && !sketched) msg("SKETCH_N=", sketch_n, "ignored (", ncol(obj), "cells, NORM_METHOD=", norm, ")")

# variable genes by HVG_METHOD; deviance and pearson fall back to vst when their package is missing
select_hvg <- function(obj, n = n_var, method = hvg_method) {
  if (method == "deviance" && has_pkg("scry")) {
    cnt <- LayerData(JoinLayers(obj), layer = "counts")
    dev <- scry::devianceFeatureSelection(cnt)
    VariableFeatures(obj) <- names(sort(dev, decreasing = TRUE))[seq_len(min(n, length(dev)))]
    msg("HVG_METHOD=deviance:", length(VariableFeatures(obj)), "genes by binomial deviance")
  } else if (method == "pearson" && has_pkg("sctransform")) {
    cnt <- LayerData(JoinLayers(obj), layer = "counts")
    ga <- sctransform::vst(cnt, vst.flavor = "v2", verbosity = 0)$gene_attr
    VariableFeatures(obj) <- rownames(ga)[order(ga$residual_variance, decreasing = TRUE)][seq_len(min(n, nrow(ga)))]
    msg("HVG_METHOD=pearson:", length(VariableFeatures(obj)), "genes by Pearson residual variance")
  } else {
    if (method != "vst") msg("HVG_METHOD=", method, "not available - using vst")
    obj <- FindVariableFeatures(obj, nfeatures = n)
  }
  obj
}
de_factor  <- ev("DE_FACTOR", "condition")
if (!int_group %in% colnames(obj@meta.data)) stop("INTEGRATION_GROUP=", int_group, " is not a metadata column")
if (int_method != "none" && int_group == de_factor) cat(
  "\n!!!! INTEGRATION_GROUP (", int_group, ") is the same as DE_FACTOR !!!!\n",
  "!!!! Integrating over the factor you test removes the effect you test (07/08 will see\n",
  "!!!! a flattened difference). Integrate over `sample` (the default) unless you have\n",
  "!!!! a reason; see learn/design#integration.\n\n")

# ---- cell-cycle scores (optional; genes mapped through orthologs) ---------------
vars_regress <- NULL
if (nzchar(cc_tsv) && file.exists(cc_tsv)) {
  cc <- read.delim(cc_tsv, stringsAsFactors = FALSE)
  s_genes   <- intersect(cc$gene[tolower(cc$phase) == "s"],   rownames(obj))
  g2m_genes <- intersect(cc$gene[tolower(cc$phase) == "g2m"], rownames(obj))
  msg(length(s_genes), "S and", length(g2m_genes), "G2M genes found in the matrix")
  if (length(s_genes) >= 10 && length(g2m_genes) >= 10) {
    obj <- NormalizeData(obj)
    obj <- JoinLayers(obj)
    obj <- CellCycleScoring(obj, s.features = s_genes, g2m.features = g2m_genes, set.ident = FALSE)
    obj[["RNA"]] <- split(obj[["RNA"]], f = obj$sample)   # back to per-sample layers for integration
    write_tsv(as.data.frame.matrix(table(obj$sample, obj$Phase)),
              file.path(od, "cell_cycle_phase_by_sample.tsv"), rownames_as = "sample")
    if (cc_reg) { vars_regress <- c("S.Score", "G2M.Score"); msg("CC_REGRESS=1: regressing cell-cycle scores") }
  } else msg("too few cell-cycle genes matched - scoring skipped")
}

# ---- normalization + PCA ----------------------------------------------------------
# Seurat v5: merged objects keep per-sample layers, which is what IntegrateLayers wants.
if (norm == "sct") {
  has_pkg("glmGamPoi")
  obj <- SCTransform(obj, vst.flavor = "v2", variable.features.n = n_var,
                     vars.to.regress = vars_regress, verbose = FALSE)
  obj <- RunPCA(obj, npcs = max(n_pcs, 50))
} else if (norm == "scran") {
  # pooled size factors (Lun 2016): robust to the zero-heavy counts of low-depth cells
  suppressPackageStartupMessages({ library(scran); library(SingleCellExperiment) })
  j <- JoinLayers(obj); sce <- SingleCellExperiment(list(counts = LayerData(j, layer = "counts")))
  set.seed(SEED); sce <- computeSumFactors(sce, clusters = quickCluster(sce, min.size = 50))
  sf <- sizeFactors(sce); sf[sf <= 0] <- min(sf[sf > 0])
  obj$scran_size_factor <- sf
  obj <- NormalizeData(obj, scale.factor = 1e4)   # placeholder layers; overwritten below
  nd <- log1p(t(t(LayerData(j, layer = "counts")) / sf) * 1e4 / mean(1e4 / sf))
  obj <- JoinLayers(obj); LayerData(obj, layer = "data") <- as(nd, "dgCMatrix")
  obj <- select_hvg(obj)
  obj <- ScaleData(obj, vars.to.regress = vars_regress)
  obj <- RunPCA(obj, npcs = max(n_pcs, 50))
  obj[["RNA"]] <- split(obj[["RNA"]], f = obj$sample)
} else {
  obj <- NormalizeData(obj)
  obj <- select_hvg(obj)
  if (sketched) {
    # Seurat v5 sketch: SKETCH_N cells chosen by leverage score stand in for the atlas
    # until the end of this script, when clusters and embeddings are projected to every cell
    obj <- SketchData(obj, ncells = sketch_n, method = "LeverageScore", sketched.assay = "sketch")
    DefaultAssay(obj) <- "sketch"
    obj <- select_hvg(obj)
    msg("SKETCH_N=", sketch_n, ": PCA, integration and clustering on", sketch_n, "of", ncol(obj), "cells")
  }
  obj <- ScaleData(obj, vars.to.regress = vars_regress)
  obj <- RunPCA(obj, npcs = max(n_pcs, 50))
}
save_plot(ElbowPlot(obj, ndims = 50), file.path(od, "pca_elbow.pdf"), w = 7, h = 5)

# ---- integration metric: how mixed are samples among each cell's neighbours? -----
# Entropy of sample labels among k nearest neighbours, averaged over cells, as a
# fraction of the maximum (1 = perfectly mixed). Compared before (PCA) and after
# (Harmony). LISI (Korsunsky 2019) is added when the lisi package is installed.
mixing <- function(emb, labels, k = 30, n = 5000) {
  set.seed(SEED); idx <- if (nrow(emb) > n) sample(nrow(emb), n) else seq_len(nrow(emb))
  nn <- RANN::nn2(emb, emb[idx, , drop = FALSE], k = k + 1)$nn.idx[, -1, drop = FALSE]
  nl <- length(unique(labels))
  ent <- apply(nn, 1, function(r) { p <- table(labels[r]) / k; -sum(p * log(p)) })
  mean(ent) / log(nl)
}

# ---- integration: Harmony (default), Seurat CCA / RPCA anchors, or none ----------------
# The integrated reduction is always called "harmony" so every later step (06-10, J01,
# tools) finds it; its contents depend on INTEGRATION_METHOD (recorded below).
normm <- if (norm == "sct") "SCT" else "LogNormalize"
if (int_group != "sample") obj[["RNA"]] <- split(JoinLayers(obj)[["RNA"]], f = obj@meta.data[[int_group]])
if (int_method == "harmony") {
  obj <- IntegrateLayers(obj, method = HarmonyIntegration, orig.reduction = "pca", new.reduction = "harmony",
                         normalization.method = normm, theta = theta, verbose = FALSE)
} else if (int_method %in% c("cca", "rpca")) {
  # Seurat v5 anchor integration (what Healey 2024/2026 used: SCT + CCA anchors)
  obj <- IntegrateLayers(obj, method = if (int_method == "cca") CCAIntegration else RPCAIntegration,
                         orig.reduction = "pca", new.reduction = "harmony",
                         normalization.method = normm, k.weight = min(100, floor(min(table(obj@meta.data[[int_group]])) / 2)), verbose = FALSE)
} else if (int_method == "none") {
  obj[["harmony"]] <- CreateDimReducObject(embeddings = Embeddings(obj, "pca"), key = "harmony_", assay = DefaultAssay(obj))
  msg("INTEGRATION_METHOD=none: downstream uses PCA (reduction still named 'harmony')")
} else stop("INTEGRATION_METHOD must be harmony, cca, rpca or none")
if (norm != "sct") obj <- JoinLayers(obj)
msg("integration:", int_method, "over", int_group)

# before/after UMAPs (the integration guard: did it remove batch and keep biology?)
safe_plot({
  tmp <- RunUMAP(obj, reduction = "pca", dims = 1:n_pcs, reduction.name = "umap_pre", verbose = FALSE)
  tmp <- RunUMAP(tmp, reduction = "harmony", dims = 1:n_pcs, reduction.name = "umap_post", verbose = FALSE)
  p <- (DimPlot(tmp, reduction = "umap_pre", group.by = int_group) + ggtitle(paste("before integration, by", int_group))) +
       (DimPlot(tmp, reduction = "umap_post", group.by = int_group) + ggtitle(paste("after", int_method, "by", int_group))) +
       (DimPlot(tmp, reduction = "umap_pre", group.by = de_factor) + ggtitle(paste("before, by", de_factor))) +
       (DimPlot(tmp, reduction = "umap_post", group.by = de_factor) + ggtitle(paste("after, by", de_factor)))
  save_plot(p, file.path(od, "umap_before_after_integration.pdf"), w = 14, h = 11)
})

if (do_metric) safe_plot({
  pcs <- Embeddings(obj, "pca")[, 1:n_pcs]; hm <- Embeddings(obj, "harmony")[, 1:n_pcs]
  labs <- obj@meta.data[[int_group]]
  m <- data.frame(embedding = c("pca", int_method), group = int_group,
                  mixing_entropy = c(mixing(pcs, labs), mixing(hm, labs)), n_groups = length(unique(labs)))
  if (suppressWarnings(requireNamespace("lisi", quietly = TRUE))) {
    md <- data.frame(g = labs)
    m$mean_iLISI <- c(mean(lisi::compute_lisi(pcs, md, "g")$g), mean(lisi::compute_lisi(hm, md, "g")$g))
  }
  write_tsv(m, file.path(od, "integration_metrics.tsv"))
  print(m)
})

# ---- PC sweep: how many PCs? clusters and mixing at each (optional) ------------------
if (nzchar(pc_sweep)) safe_plot({
  rows <- list(); labs <- obj@meta.data[[int_group]]
  for (k in as.integer(strsplit(pc_sweep, ",")[[1]])) {
    k <- min(k, ncol(Embeddings(obj, "harmony")))
    t2 <- FindNeighbors(obj, reduction = "harmony", dims = 1:k, verbose = FALSE)
    t2 <- FindClusters(t2, resolution = res, verbose = FALSE)
    rows[[as.character(k)]] <- data.frame(n_pcs = k, n_clusters = length(unique(Idents(t2))),
                                          mixing_entropy = mixing(Embeddings(obj, "harmony")[, 1:k], labs))
  }
  sw <- bind_rows(rows); write_tsv(sw, file.path(od, "pc_sweep.tsv")); print(sw)
  msg("PC_SWEEP done; N_PCS used downstream =", n_pcs)
})

# ---- clustering sweep: which resolution gives stable clusters? -----------------------
obj <- FindNeighbors(obj, reduction = "harmony", dims = 1:n_pcs)
if (nzchar(sweep)) safe_plot({
  rs <- as.numeric(strsplit(sweep, ",")[[1]])
  pre <- paste0(DefaultAssay(obj), "_snn_res.")
  sil_rows <- list()
  set.seed(SEED)
  sub <- if (ncol(obj) > 5000) sample(ncol(obj), 5000) else seq_len(ncol(obj))
  hm <- Embeddings(obj, "harmony")[sub, 1:n_pcs]
  d  <- dist(hm)
  for (r in rs) {
    obj <- FindClusters(obj, resolution = r, verbose = FALSE)
    cl <- as.integer(as.character(obj@meta.data[[paste0(pre, r)]]))[sub]
    s  <- if (length(unique(cl)) > 1) mean(cluster::silhouette(cl, d)[, "sil_width"]) else NA
    sil_rows[[as.character(r)]] <- data.frame(resolution = r,
      n_clusters = length(unique(obj@meta.data[[paste0(pre, r)]])), mean_silhouette = s)
  }
  sil <- bind_rows(sil_rows); write_tsv(sil, file.path(od, "resolution_sweep.tsv")); print(sil)
  save_plot(ggplot(sil, aes(resolution, mean_silhouette)) + geom_line() + geom_point() +
              geom_text(aes(label = n_clusters), vjust = -0.8) + theme_bw() +
              labs(title = "Resolution sweep: mean silhouette (labels = number of clusters)"),
            file.path(od, "resolution_sweep_silhouette.pdf"), w = 7, h = 5)
  if (suppressWarnings(requireNamespace("clustree", quietly = TRUE)))
    save_plot(clustree::clustree(obj, prefix = pre),
              file.path(od, "resolution_sweep_clustree.pdf"), w = 12, h = 10)
})

# ---- final clustering at CLUSTER_RES ------------------------------------------------------
obj <- FindClusters(obj, resolution = res)
obj <- RunUMAP(obj, reduction = "harmony", dims = 1:n_pcs, return.model = sketched)

if (sketched) {
  # project the sketch's integration, clusters and UMAP onto every cell, then carry on with
  # the full object so every later step sees all cells (reduction names kept: harmony, umap)
  obj <- ProjectIntegration(obj, sketched.assay = "sketch", assay = "RNA", reduction = "harmony", reduction.name = "harmony.full")
  obj <- ProjectData(obj, assay = "RNA", sketched.assay = "sketch", sketched.reduction = "harmony", full.reduction = "harmony.full",
                     dims = 1:n_pcs, refdata = list(cluster_full = "seurat_clusters"), umap.model = "umap")
  DefaultAssay(obj) <- "RNA"
  obj[["harmony"]] <- CreateDimReducObject(embeddings = Embeddings(obj, "harmony.full"), key = "harmony_", assay = "RNA")
  if ("full.umap" %in% Reductions(obj)) obj[["umap"]] <- CreateDimReducObject(embeddings = Embeddings(obj, "full.umap"), key = "UMAP_", assay = "RNA")
  else obj <- RunUMAP(obj, reduction = "harmony", dims = 1:n_pcs)
  obj$seurat_clusters <- factor(obj$cluster_full); Idents(obj) <- obj$seurat_clusters
  obj[["sketch"]] <- NULL; obj[["harmony.full"]] <- NULL
  msg("sketch projected to all", ncol(obj), "cells;", length(levels(obj)), "clusters")
}

save_plot(DimPlot(obj, label = TRUE) + NoLegend(),
          file.path(od, "umap_clusters.pdf"))
save_plot(DimPlot(obj, group.by = "sample"),
          file.path(od, "umap_by_sample.pdf"))
save_plot(DimPlot(obj, group.by = "condition"),
          file.path(od, "umap_by_condition.pdf"))
save_plot(DimPlot(obj, split.by = "condition", label = TRUE) + NoLegend(),
          file.path(od, "umap_split_condition.pdf"), w = 14, h = 6)
if ("Phase" %in% colnames(obj@meta.data)) {
  save_plot(DimPlot(obj, group.by = "Phase"), file.path(od, "umap_cell_cycle_phase.pdf"))
  write_tsv(as.data.frame.matrix(table(Idents(obj), obj$Phase)),
            file.path(od, "cell_cycle_phase_by_cluster.tsv"), rownames_as = "cluster")
}
# per-sample share of each cluster: a cluster that is >80% one sample is suspicious
tab <- as.data.frame.matrix(table(Idents(obj), obj$sample))
write_tsv(tab, file.path(od, "cluster_by_sample_counts.tsv"), rownames_as = "cluster")
frac_max <- apply(prop.table(as.matrix(tab), 1), 1, max)
if (any(frac_max > 0.8)) msg("clusters dominated (>80%) by one sample:",
                             paste(rownames(tab)[frac_max > 0.8], collapse = ", "))
# per-cluster mixing (LISI per cluster, as in the papers): which clusters are one sample / one species?
if (do_metric) safe_plot({
  hm <- Embeddings(obj, "harmony")[, 1:n_pcs]; labs <- obj@meta.data[[int_group]]
  cl <- as.character(Idents(obj)); rows <- list()
  for (c in unique(cl)) { i <- which(cl == c); if (length(i) < 30) next
    sub <- if (length(i) > 2000) sample(i, 2000) else i
    r <- data.frame(cluster = c, n_cells = length(i), n_groups_present = length(unique(labs[i])),
                    mixing_entropy = mixing(hm[sub, , drop = FALSE], labs[sub], k = min(30, length(sub) - 1)))
    if (suppressWarnings(requireNamespace("lisi", quietly = TRUE)))
      r$mean_iLISI <- mean(lisi::compute_lisi(hm[sub, , drop = FALSE], data.frame(g = labs[sub]), "g", perplexity = min(30, floor(length(sub) / 3)))$g)
    rows[[c]] <- r }
  pm <- bind_rows(rows); write_tsv(pm, file.path(od, "mixing_per_cluster.tsv"))
  low <- pm$cluster[pm$mixing_entropy < 0.3]
  if (length(low)) msg("poorly mixed clusters (entropy < 0.3):", paste(low, collapse = ", "), "- sample- or species-specific, or a batch effect")
})

msg("clusters:", length(levels(obj)), "at resolution", res, "| normalization:", norm)
writeLines(c(paste0("CLUSTER_RES=", res), paste0("N_PCS=", n_pcs), paste0("NORM_METHOD=", norm),
             paste0("INTEGRATION_METHOD=", int_method), paste0("INTEGRATION_GROUP=", int_group),
             paste0("N_VARIABLE=", n_var), paste0("HVG_METHOD=", hvg_method), paste0("SKETCH_N=", if (sketched) sketch_n else 0), paste0("HARMONY_THETA=", theta),
             paste0("n_clusters=", length(levels(obj)))),
           file.path(od, "clustering_settings_used.txt"))
saveRDS(obj, file.path(DATA, "05_integrated.rds"))
msg("wrote", file.path(DATA, "05_integrated.rds"))
