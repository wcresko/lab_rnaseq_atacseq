# A04_atac_doublets.R — doublet calling for scATAC with scDblFinder in its
# ATAC mode (peaks aggregated into a few meta-features), per sample.
# In:  ${ATAC_DATA}/A03_merged_qc.rds   Out: ${ATAC_DATA}/A04_dedoub.rds, ${ATAC_OUT}/A04_doublets/
# ATAC_DOUBLETS_REMOVE=1 (default) drops called doublets; 0 annotates only.

source("wf_common.R"); source("wf_atac.R")
suppressPackageStartupMessages({ library(scDblFinder); library(SingleCellExperiment) })
od  <- outdir("A04_doublets")
obj <- readRDS(file.path(DATA, "A03_merged_qc.rds"))
remove_dbl <- evn("ATAC_DOUBLETS_REMOVE", 1) == 1

counts <- LayerData(obj, assay = "peaks", layer = "counts")
sce <- SingleCellExperiment(assays = list(counts = counts))
sce$sample <- obj$sample
set.seed(1)
# Settings from the scDblFinder scATAC vignette: aggregate correlated peaks
# into ~25 meta-features and compute distances on them directly.
sce <- scDblFinder(sce, samples = "sample", aggregateFeatures = TRUE,
                   nfeatures = 25, processing = "normFeatures")
obj$dbl_class <- sce$scDblFinder.class
obj$dbl_score <- sce$scDblFinder.score

tab <- as.data.frame.matrix(table(obj$sample, obj$dbl_class))
tab$pct_doublet <- round(100 * tab$doublet / rowSums(tab), 2)
write.table(cbind(sample = rownames(tab), tab), file.path(od, "doublet_summary.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
print(tab)
save_plot(ggplot(obj@meta.data, aes(sample, dbl_score, fill = dbl_class)) +
            geom_violin(scale = "width") + theme_bw() +
            theme(axis.text.x = element_text(angle = 45, hjust = 1)),
          file.path(od, "doublet_scores.pdf"), w = 9, h = 5)

if (remove_dbl) {
  n0 <- ncol(obj); obj <- obj[, obj$dbl_class == "singlet"]
  msg("removed", n0 - ncol(obj), "doublets;", ncol(obj), "cells remain")
} else msg("ATAC_DOUBLETS_REMOVE=0: doublets annotated, not removed")

saveRDS(obj, file.path(DATA, "A04_dedoub.rds"))
msg("wrote", file.path(DATA, "A04_dedoub.rds"))
