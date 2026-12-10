# A04_atac_doublets.R — doublet calling for scATAC, per sample.
#
# In plain words:
#   Finds droplets that held two nuclei, either by simulating mixtures
#   (scDblFinder) or by using the fact that a diploid nucleus cannot have more
#   than two fragments at one position (AMULET).
#
# In:  ${ATAC_DATA}/A03_merged_qc.rds   Out: ${ATAC_DATA}/A04_dedoub.rds, ${ATAC_OUT}/A04_doublets/
# ATAC_DOUBLET_METHOD  scdblfinder (default): simulation-based, peaks aggregated
#                      into meta-features (scDblFinder ATAC mode)
#                      amulet: sites with >2 reads in one nucleus, impossible for a
#                      diploid cell (AMULET, Thibodeau 2021; needs the fragment files);
#                      works best for deeply sequenced libraries
#                      both: a cell is a doublet if either method calls it
# ATAC_DOUBLETS_REMOVE=1 (default) drops called doublets; 0 annotates only.

source("wf_common.R"); source("wf_atac.R")
suppressPackageStartupMessages({ library(scDblFinder); library(SingleCellExperiment) })
od  <- outdir("A04_doublets")
obj <- readRDS(file.path(DATA, "A03_merged_qc.rds"))
remove_dbl <- evn("ATAC_DOUBLETS_REMOVE", 1) == 1
method <- tolower(ev("ATAC_DOUBLET_METHOD", "scdblfinder"))
stopifnot(method %in% c("scdblfinder", "amulet", "both"))
st <- read_samples()

obj$dbl_class <- "singlet"; obj$dbl_score <- NA_real_; obj$amulet_q <- NA_real_

if (method %in% c("scdblfinder", "both")) {
  counts <- LayerData(obj, assay = "peaks", layer = "counts")
  sce <- SingleCellExperiment(assays = list(counts = counts))
  sce$sample <- obj$sample
  set.seed(SEED)
  # Settings from the scDblFinder scATAC vignette: aggregate correlated peaks
  # into ~25 meta-features and compute distances on them directly.
  sce <- scDblFinder(sce, samples = "sample", aggregateFeatures = TRUE,
                     nfeatures = 25, processing = "normFeatures")
  obj$dbl_class_scdbl <- sce$scDblFinder.class
  obj$dbl_score <- sce$scDblFinder.score
  obj$dbl_class <- as.character(obj$dbl_class_scdbl)
}

if (method %in% c("amulet", "both")) {
  # AMULET per sample: fragment file + the cells of that sample. Returns a
  # q-value per cell (small = too many multi-read sites = likely doublet).
  obj$dbl_class_amulet <- "singlet"
  for (sid in unique(obj$sample)) {
    frag <- file.path(COUNTS, sid, "outs", "fragments.tsv.gz")
    cells_sid <- colnames(obj)[obj$sample == sid]
    bcs <- sub(paste0("^", sid, "_"), "", cells_sid)          # back to raw barcodes
    res <- tryCatch({
      a <- amulet(frag, barcodes = paste0(bcs, "-1"))
      a$cell <- paste0(sid, "_", sub("-1$", "", rownames(a)))
      a
    }, error = function(e) { msg("AMULET failed for", sid, ":", conditionMessage(e)); NULL })
    if (!is.null(res)) {
      q <- res$q.value[match(cells_sid, res$cell)]
      obj$amulet_q[obj$sample == sid] <- q
      obj$dbl_class_amulet[obj$sample == sid] <- ifelse(!is.na(q) & q < 0.05, "doublet", "singlet")
    }
  }
  if (method == "amulet") obj$dbl_class <- obj$dbl_class_amulet
  else obj$dbl_class <- ifelse(obj$dbl_class == "doublet" | obj$dbl_class_amulet == "doublet", "doublet", "singlet")
}

tab <- as.data.frame.matrix(table(obj$sample, factor(obj$dbl_class, levels = c("singlet", "doublet"))))
tab$pct_doublet <- round(100 * tab$doublet / rowSums(tab), 2)
tab$method <- method
write_tsv(cbind(sample = rownames(tab), tab), file.path(od, "doublet_summary.tsv"))
print(tab)
if (!all(is.na(obj$dbl_score))) safe_plot(
  save_plot(ggplot(obj@meta.data, aes(sample, dbl_score, fill = dbl_class)) +
              geom_violin(scale = "width") + theme_bw() +
              theme(axis.text.x = element_text(angle = 45, hjust = 1)),
            file.path(od, "doublet_scores.pdf"), w = 9, h = 5))

if (remove_dbl) {
  n0 <- ncol(obj); obj <- obj[, obj$dbl_class == "singlet"]
  msg("removed", n0 - ncol(obj), "doublets (", method, ");", ncol(obj), "cells remain")
} else msg("ATAC_DOUBLETS_REMOVE=0: doublets annotated, not removed")

saveRDS(obj, file.path(DATA, "A04_dedoub.rds"))
msg("wrote", file.path(DATA, "A04_dedoub.rds"))
