# 04_doublets.R — doublet calling with scDblFinder, per sample.
# At ~8k cells/sample loaded, expect ~6-8% doublets; carrying them forward
# contaminates clusters, markers, DE, and trajectories.
#
# In plain words:
#   Sometimes two cells land in one droplet and look like a single strange cell.
#   This step finds those doublets by simulating what mixtures of real cells
#   would look like, then removes or flags them.
#
# In:  ${DATA}/03_merged_qc.rds
# Out: ${DATA}/04_merged_dedoub.rds, table/plot in ${OUT}/04_doublets/
# DOUBLETS_REMOVE=1 (default) drops called doublets; 0 annotates only.

source("wf_common.R")
suppressPackageStartupMessages({ library(scDblFinder); library(SingleCellExperiment) })
od  <- outdir("04_doublets")
obj <- readRDS(file.path(DATA, "03_merged_qc.rds"))
remove_dbl <- evn("DOUBLETS_REMOVE", 1) == 1

# scDblFinder runs per sample (samples=) so inter-sample barcode collisions
# and depth differences don't skew the simulation.
sce <- as.SingleCellExperiment(JoinLayers(obj))
set.seed(1)
sce <- scDblFinder(sce, samples = "sample")
obj$dbl_class <- sce$scDblFinder.class
obj$dbl_score <- sce$scDblFinder.score

tab <- as.data.frame.matrix(table(obj$sample, obj$dbl_class))
tab$pct_doublet <- round(100 * tab$doublet / rowSums(tab), 2)
write.table(cbind(sample = rownames(tab), tab),
            file.path(od, "doublet_summary.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
print(tab)

p <- ggplot(obj@meta.data, aes(sample, dbl_score, fill = dbl_class)) +
  geom_violin(scale = "width") + theme_bw() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))
save_plot(p, file.path(od, "doublet_scores.pdf"), w = 9, h = 5)

if (remove_dbl) {
  n0 <- ncol(obj)
  obj <- obj[, obj$dbl_class == "singlet"]
  msg("removed", n0 - ncol(obj), "doublets;", ncol(obj), "cells remain")
} else {
  msg("DOUBLETS_REMOVE=0: doublets annotated (dbl_class/dbl_score), not removed")
}

saveRDS(obj, file.path(DATA, "04_merged_dedoub.rds"))
msg("wrote", file.path(DATA, "04_merged_dedoub.rds"))
