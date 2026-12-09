# 10_trajectory_export.R — slingshot trajectories + export .h5ad for
# scVelo. (Module 15, R half. CellChat is intentionally absent: its
# ligand-receptor databases cover human/mouse/zebrafish only — see RUN_GUIDE.)
#
# In plain words:
#   Orders cells along continuous paths (lineages) when the data contain a
#   process such as differentiation, and writes the object in the format the
#   Python velocity steps read.
#
# In:  ${DATA}/06_annotated.rds
# Out: ${DATA}/10_trajectory.rds, ${DATA}/10_for_velocity.h5ad,
#      plots/tables in ${OUT}/10_trajectory/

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

# ---- export for scVelo (12): counts + metadata + UMAP as .h5ad ----------
# RETICULATE_PYTHON (set in run_R_steps.sbatch) must point at the Python env,
# which is where anndata lives.
slim <- DietSeurat(obj, assays = "RNA", dimreducs = c("umap", "harmony"))
sceasy::convertFormat(slim, from = "seurat", to = "anndata",
                      outFile = file.path(DATA, "10_for_velocity.h5ad"),
                      main_layer = "counts")
msg("wrote", file.path(DATA, "10_for_velocity.h5ad"))
