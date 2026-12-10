# 04_doublets.R — doublet calling per sample: scDblFinder (default), Scrublet
# (through reticulate, as in the lab's papers), or both (DOUBLET_METHOD).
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
# DOUBLET_METHOD=scdblfinder | scrublet | both. "both" calls a doublet when either
#   method does; both scores are kept (dbl_score = scDblFinder, scrublet_score).
#   Scrublet needs the Python env (PY_ENV_PATH) with scrublet installed.

source("wf_common.R")
suppressPackageStartupMessages({ library(scDblFinder); library(SingleCellExperiment) })
od  <- outdir("04_doublets")
obj <- readRDS(file.path(DATA, "03_merged_qc.rds"))
remove_dbl <- evn("DOUBLETS_REMOVE", 1) == 1
method <- tolower(ev("DOUBLET_METHOD", "scdblfinder"))
obj <- JoinLayers(obj)

if (method %in% c("scdblfinder", "both")) {
  # scDblFinder runs per sample (samples=) so inter-sample barcode collisions
  # and depth differences don't skew the simulation.
  sce <- as.SingleCellExperiment(obj)
  set.seed(SEED)
  sce <- scDblFinder(sce, samples = "sample")
  obj$dbl_class <- as.character(sce$scDblFinder.class)
  obj$dbl_score <- sce$scDblFinder.score
}
if (method %in% c("scrublet", "both")) {
  # Scrublet per sample through reticulate (Wolock 2019); expected rate from loading
  suppressPackageStartupMessages(library(reticulate))
  pp <- ev("PY_ENV_PATH"); if (nzchar(pp) && dir.exists(pp)) use_condaenv(pp, required = TRUE)
  scr <- import("scrublet"); np <- import("numpy")
  exp_rate <- 0.008 * evn("EXPECT_CELLS", 8000) / 1000   # ~0.8% per 1000 cells loaded (10x)
  obj$scrublet_score <- NA_real_; obj$scrublet_class <- NA_character_
  for (sid in unique(obj$sample)) {
    cells <- colnames(obj)[obj$sample == sid]
    m <- Matrix::t(LayerData(obj, layer = "counts")[, cells])
    sc <- scr$Scrublet(r_to_py(m), expected_doublet_rate = exp_rate, random_state = 1L)
    res <- sc$scrub_doublets(min_counts = 2, min_cells = 3, min_gene_variability_pctl = 85, n_prin_comps = 30L, verbose = FALSE)
    sco <- as.numeric(py_to_r(res[[1]])); pred <- py_to_r(res[[2]])
    if (is.null(pred) || all(is.na(pred))) { sc$call_doublets(threshold = 0.25); pred <- py_to_r(sc$predicted_doublets_); msg(sid, ": scrublet threshold not found, using 0.25") }
    obj$scrublet_score[match(cells, colnames(obj))] <- sco
    obj$scrublet_class[match(cells, colnames(obj))] <- ifelse(as.logical(pred), "doublet", "singlet")
    msg(sid, ": scrublet called", sum(as.logical(pred)), "doublets of", length(cells), "(expected rate", round(exp_rate, 3), ")")
  }
  if (method == "scrublet") { obj$dbl_class <- obj$scrublet_class; obj$dbl_score <- obj$scrublet_score }
  else obj$dbl_class <- ifelse(obj$dbl_class == "doublet" | obj$scrublet_class == "doublet", "doublet", "singlet")
}
if (!method %in% c("scdblfinder", "scrublet", "both")) stop("DOUBLET_METHOD must be scdblfinder, scrublet or both")
obj$dbl_method <- method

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
  obj[["RNA"]] <- split(obj[["RNA"]], f = obj$sample)   # per-sample layers again for 05
  msg("removed", n0 - ncol(obj), "doublets;", ncol(obj), "cells remain")
} else {
  msg("DOUBLETS_REMOVE=0: doublets annotated (dbl_class/dbl_score), not removed")
  obj[["RNA"]] <- split(obj[["RNA"]], f = obj$sample)
}

saveRDS(obj, file.path(DATA, "04_merged_dedoub.rds"))
msg("wrote", file.path(DATA, "04_merged_dedoub.rds"))
