# 10_trajectory_export.R — slingshot trajectories + export .h5ad for
# scVelo. (Module 15, R half. CellChat is intentionally absent: its
# ligand-receptor databases cover human/mouse/zebrafish only — see the Steps page.)
#
# In plain words:
#   Orders cells along continuous paths (lineages) when the data contain a
#   process such as differentiation, and writes the object in the format the
#   Python velocity steps read.
#
# In:  ${DATA}/06_annotated.rds
# Out: ${DATA}/10_trajectory.rds, ${DATA}/10_for_velocity.h5ad,
#      plots/tables in ${OUT}/10_trajectory/
#
# CYTOTRACE=1: CytoTRACE2 potency scores (Gulati 2020; Kang 2024) on
#   CYTOTRACE_N cells per cluster (125 in the papers), per CYTOTRACE_BY level
#   (e.g. species) when set, restricted to the cell types in CYTOTRACE_LINEAGES
#   (comma-separated) when set. Writes cytotrace_by_celltype.tsv and a UMAP; the
#   per-cell score is added to the object as `cytotrace`. Needs the CytoTRACE2
#   R package (envs/environment_r.yml). An orthogonal check of the slingshot
#   direction: potency should fall along pseudotime.

source("wf_common.R")
suppressPackageStartupMessages({ library(slingshot); library(SingleCellExperiment) })
od  <- outdir("10_trajectory")
obj <- readRDS(file.path(DATA, "06_annotated.rds"))
n_pcs <- evn("N_PCS", 30)
start <- ev("TRAJ_START_CLUSTER")

sce <- as.SingleCellExperiment(obj)
args <- list(data = sce, clusterLabels = "celltype", reducedDim = "HARMONY")
if (nzchar(start)) args$start.clus <- start
sce <- do.call(slingshot, args)

pt <- as.data.frame(slingPseudotime(sce))
pt$cell <- rownames(pt); pt$celltype <- sce$celltype
write.table(pt, file.path(od, "pseudotime.tsv"), sep = "\t",
            quote = FALSE, row.names = FALSE)

# Curves drawn over UMAP. Inference ran in HARMONY space (robust), so the
# curves must be re-embedded into UMAP coordinates before plotting — plotting
# harmony-space curves on a UMAP scatter puts them in the wrong place.
emb  <- embedCurves(sce, "UMAP")
umap <- reducedDim(sce, "UMAP")
for (dev_fun in c("pdf", "png")) {
  if (dev_fun == "pdf") pdf(file.path(od, "slingshot_umap.pdf"), width = 9, height = 8)
  else png(file.path(od, "slingshot_umap.png"), width = 1350, height = 1200, res = 150)
  plot(umap, col = as.factor(sce$celltype), pch = 16, cex = 0.4,
       xlab = "UMAP1", ylab = "UMAP2")
  lines(SlingshotDataSet(emb), lwd = 2, col = "black")
  legend("topright", legend = levels(as.factor(sce$celltype)),
         col = seq_along(levels(as.factor(sce$celltype))), pch = 16, cex = 0.6)
  dev.off()
}
msg(ncol(slingPseudotime(sce)), "lineages inferred")
saveRDS(SlingshotDataSet(sce), file.path(DATA, "10_trajectory.rds"))

# ---- CytoTRACE2 potency (optional) ---------------------------------------------------------
if (evn("CYTOTRACE", 0) == 1) safe_plot({
  if (!has_pkg("CytoTRACE2")) stop("CYTOTRACE=1 but CytoTRACE2 is not installed (see envs/environment_r.yml)")
  n_per <- evn("CYTOTRACE_N", 125); by <- ev("CYTOTRACE_BY"); lin <- ev("CYTOTRACE_LINEAGES")
  cells <- colnames(obj)
  if (nzchar(lin)) cells <- cells[obj$celltype %in% trimws(strsplit(lin, ",")[[1]])]
  grp <- if (nzchar(by) && by %in% colnames(obj@meta.data)) obj@meta.data[cells, by] else rep("all", length(cells))
  set.seed(SEED)
  pick <- unlist(lapply(split(cells, list(obj$celltype[match(cells, colnames(obj))], grp), drop = TRUE),
                        function(x) if (length(x) > n_per) sample(x, n_per) else x))
  msg("CytoTRACE2 on", length(pick), "cells (", n_per, "per cluster", if (nzchar(by)) paste("per", by) else "", ")")
  cts <- LayerData(JoinLayers(obj), layer = "counts")[, pick]
  res <- CytoTRACE2::cytotrace2(as.matrix(cts), species = "human", is_seurat = FALSE, ncores = max(1, as.integer(Sys.getenv("SLURM_CPUS_PER_TASK", 4))))
  sc <- res$CytoTRACE2_Score; names(sc) <- rownames(res)
  obj$cytotrace <- NA_real_; obj$cytotrace[match(names(sc), colnames(obj))] <- sc
  obj$cytotrace_potency <- NA_character_; obj$cytotrace_potency[match(rownames(res), colnames(obj))] <- as.character(res$CytoTRACE2_Potency)
  ct <- obj@meta.data[pick, ] |> group_by(celltype, group = grp[match(pick, cells)]) |>
    summarise(n = n(), median_cytotrace = round(median(cytotrace, na.rm = TRUE), 3), .groups = "drop") |> arrange(desc(median_cytotrace))
  write_tsv(ct, file.path(od, "cytotrace_by_celltype.tsv")); print(ct)
  save_plot(FeaturePlot(obj, "cytotrace", cells = pick, order = TRUE) + ggtitle("CytoTRACE2 potency (1 = least differentiated)"),
            file.path(od, "umap_cytotrace.pdf"))
  # potency along pseudotime, per lineage: a sanity check of direction
  ptm <- slingPseudotime(sce); rows <- list()
  for (l in colnames(ptm)) { ok <- !is.na(ptm[pick, l]) & !is.na(obj$cytotrace[match(pick, colnames(obj))])
    if (sum(ok) > 30) rows[[l]] <- data.frame(lineage = l, n = sum(ok), spearman_pseudotime_vs_potency = round(cor(ptm[pick, l][ok], obj$cytotrace[match(pick, colnames(obj))][ok], method = "spearman"), 3)) }
  if (length(rows)) { pl <- bind_rows(rows); write_tsv(pl, file.path(od, "cytotrace_vs_pseudotime.tsv")); print(pl)
    if (any(pl$spearman_pseudotime_vs_potency > 0.3)) msg("WARNING: potency RISES along pseudotime in some lineage - check TRAJ_START_CLUSTER") }
})

# ---- export for scVelo (12): counts + metadata + UMAP as .h5ad ----------
# RETICULATE_PYTHON (set in run_R_steps.sbatch) must point at the Python env,
# which is where anndata lives.
slim <- DietSeurat(JoinLayers(obj), assays = "RNA", dimreducs = c("umap", "harmony"))
sceasy::convertFormat(slim, from = "seurat", to = "anndata",
                      outFile = file.path(DATA, "10_for_velocity.h5ad"),
                      main_layer = "counts")
msg("wrote", file.path(DATA, "10_for_velocity.h5ad"))
