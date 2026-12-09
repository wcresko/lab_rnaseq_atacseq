# 05_integrate_cluster.R — normalize, Harmony integration across samples,
# cluster, UMAP. (Workshop Modules 05 + 02.)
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
#   NORM_METHOD   lognorm (default) | sct (SCTransform v2; needs glmGamPoi)
#   N_VARIABLE    variable genes (default 2000)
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
} else {
  obj <- NormalizeData(obj)
  obj <- FindVariableFeatures(obj, nfeatures = n_var)
  obj <- ScaleData(obj, vars.to.regress = vars_regress)
  obj <- RunPCA(obj, npcs = max(n_pcs, 50))
}
save_plot(ElbowPlot(obj, ndims = 50), file.path(od, "pca_elbow.pdf"), w = 7, h = 5)

# ---- integration metric: how mixed are samples among each cell's neighbours? -----
# Entropy of sample labels among k nearest neighbours, averaged over cells, as a
# fraction of the maximum (1 = perfectly mixed). Compared before (PCA) and after
# (Harmony). LISI (Korsunsky 2019) is added when the lisi package is installed.
mixing <- function(emb, labels, k = 30, n = 5000) {
  set.seed(1); idx <- if (nrow(emb) > n) sample(nrow(emb), n) else seq_len(nrow(emb))
  nn <- RANN::nn2(emb, emb[idx, , drop = FALSE], k = k + 1)$nn.idx[, -1, drop = FALSE]
  nl <- length(unique(labels))
  ent <- apply(nn, 1, function(r) { p <- table(labels[r]) / k; -sum(p * log(p)) })
  mean(ent) / log(nl)
}

# ---- Harmony ------------------------------------------------------------------------
obj <- IntegrateLayers(obj, method = HarmonyIntegration,
                       orig.reduction = "pca", new.reduction = "harmony",
                       normalization.method = if (norm == "sct") "SCT" else "LogNormalize",
                       theta = theta, verbose = FALSE)
if (norm != "sct") obj <- JoinLayers(obj)

if (do_metric) safe_plot({
  pcs <- Embeddings(obj, "pca")[, 1:n_pcs]; hm <- Embeddings(obj, "harmony")[, 1:n_pcs]
  m <- data.frame(embedding = c("pca", "harmony"),
                  sample_mixing_entropy = c(mixing(pcs, obj$sample), mixing(hm, obj$sample)),
                  n_samples = length(unique(obj$sample)))
  if (suppressWarnings(requireNamespace("lisi", quietly = TRUE))) {
    md <- data.frame(sample = obj$sample)
    m$mean_iLISI <- c(mean(lisi::compute_lisi(pcs, md, "sample")$sample),
                      mean(lisi::compute_lisi(hm,  md, "sample")$sample))
  }
  write_tsv(m, file.path(od, "integration_metrics.tsv"))
  print(m)
})

# ---- clustering sweep: which resolution gives stable clusters? -----------------------
obj <- FindNeighbors(obj, reduction = "harmony", dims = 1:n_pcs)
if (nzchar(sweep)) safe_plot({
  rs <- as.numeric(strsplit(sweep, ",")[[1]])
  pre <- paste0(DefaultAssay(obj), "_snn_res.")
  sil_rows <- list()
  set.seed(1)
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
obj <- RunUMAP(obj, reduction = "harmony", dims = 1:n_pcs)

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

msg("clusters:", length(levels(obj)), "at resolution", res, "| normalization:", norm)
writeLines(c(paste0("CLUSTER_RES=", res), paste0("N_PCS=", n_pcs), paste0("NORM_METHOD=", norm),
             paste0("N_VARIABLE=", n_var), paste0("HARMONY_THETA=", theta),
             paste0("n_clusters=", length(levels(obj)))),
           file.path(od, "clustering_settings_used.txt"))
saveRDS(obj, file.path(DATA, "05_integrated.rds"))
msg("wrote", file.path(DATA, "05_integrated.rds"))
