# 03_qc_merge.R — load each sample's Cell Ranger counts, QC, merge.
# (Workshop Module 01, adapted for own data / non-model species.)
# In:  ${COUNTS}/<sample_id>/outs/filtered_feature_bc_matrix/
# Out: ${DATA}/03_merged_qc.rds, QC plots + qc_summary.tsv in ${OUT}/03_qc/

source("wf_common.R")
od <- outdir("03_qc")
st <- read_samples()

min_feat <- evn("QC_MIN_FEATURES", 300)
max_feat <- evn("QC_MAX_FEATURES", 0)       # 0 = no cap
max_mt   <- evn("QC_MAX_MT", 0)             # 0 = skip mito filter
mito_pat <- ev("MITO_PATTERN")
mito_file <- ev("MITO_GENES_FILE")

use_soupx <- evn("SOUPX", 0) == 1
if (use_soupx) suppressPackageStartupMessages(library(SoupX))
test_mode  <- evn("TEST_MODE", 0) == 1
test_cells <- evn("TEST_CELLS", 500)

objs <- list(); qc_rows <- list()
for (i in seq_len(nrow(st))) {
  sid <- st$sample_id[i]
  msg("loading", sid)
  outs <- file.path(COUNTS, sid, "outs")
  mtx  <- Read10X(file.path(outs, "filtered_feature_bc_matrix"))

  # Optional ambient-RNA correction (SOUPX=1): SoupX estimates the ambient
  # profile from the raw (all-droplets) matrix, using cellranger's own graph
  # clusters, and returns a corrected counts matrix. tryCatch: if estimation
  # fails on an unusual sample, fall back to uncorrected with a loud message.
  if (use_soupx) {
    mtx <- tryCatch({
      raw <- Read10X(file.path(outs, "raw_feature_bc_matrix"))
      scl <- SoupChannel(raw, mtx)
      cl  <- read.csv(file.path(outs, "analysis", "clustering",
                                "gene_expression_graphclust", "clusters.csv"))
      scl <- setClusters(scl, setNames(cl$Cluster, cl$Barcode))
      scl <- autoEstCont(scl, doPlot = FALSE)
      msg(sid, "SoupX contamination estimate:",
          round(100 * scl$fit$rhoEst, 1), "%")
      adjustCounts(scl, roundToInt = TRUE)
    }, error = function(e) {
      msg("SoupX FAILED for", sid, "- using uncorrected counts:",
          conditionMessage(e)); mtx
    })
  }

  obj <- CreateSeuratObject(mtx, project = sid, min.cells = 3, min.features = 100)
  obj$sample    <- sid
  obj$condition <- st$condition[i]
  obj$replicate <- st$replicate[i]

  # Deterministic cell names ("<sample>_<barcode>") so the velocyto looms can
  # be matched to these cells in 12.
  obj <- RenameCells(obj, new.names = paste(sid, sub("-\\d+$", "", colnames(obj)), sep = "_"))

  # %mito for a non-model species: regex on gene names, or an explicit list.
  obj$percent.mt <- 0
  if (nzchar(mito_pat)) {
    obj$percent.mt <- PercentageFeatureSet(obj, pattern = mito_pat)
  } else if (nzchar(mito_file)) {
    mg <- intersect(readLines(mito_file), rownames(obj))
    if (length(mg) > 0) obj$percent.mt <- PercentageFeatureSet(obj, features = mg)
    msg(length(mg), "mito genes from", mito_file, "found in matrix")
  }

  n0 <- ncol(obj)
  keep <- obj$nFeature_RNA >= min_feat
  if (max_feat > 0) keep <- keep & obj$nFeature_RNA <= max_feat
  if (max_mt   > 0) keep <- keep & obj$percent.mt   <= max_mt
  obj <- obj[, keep]
  if (test_mode && ncol(obj) > test_cells) {
    set.seed(1)
    obj <- obj[, sample(colnames(obj), test_cells)]
    msg("TEST_MODE: subsampled", sid, "to", test_cells, "cells")
  }
  qc_rows[[sid]] <- data.frame(sample = sid, cells_loaded = n0, cells_kept = ncol(obj),
                               median_genes = median(obj$nFeature_RNA),
                               median_umis  = median(obj$nCount_RNA),
                               median_pct_mt = round(median(obj$percent.mt), 2))
  objs[[sid]] <- obj
}

merged <- if (length(objs) > 1) merge(objs[[1]], objs[-1]) else objs[[1]]

# QC plots (inspect these, tighten QC_* in config.sh, delete the checkpoint,
# and resubmit run_R_steps.sbatch for a second pass)
p1 <- VlnPlot(merged, c("nFeature_RNA", "nCount_RNA", "percent.mt"),
              group.by = "sample", pt.size = 0, ncol = 3)
save_plot(p1, file.path(od, "qc_violin_by_sample.pdf"), w = 14, h = 5)
p2 <- ggplot(merged@meta.data, aes(nCount_RNA, nFeature_RNA, colour = percent.mt)) +
  geom_point(size = 0.3) + scale_x_log10() + scale_y_log10() +
  facet_wrap(~sample) + theme_bw()
save_plot(p2, file.path(od, "qc_scatter_by_sample.pdf"), w = 12, h = 9)

qc <- bind_rows(qc_rows)
write.table(qc, file.path(od, "qc_summary.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
print(qc)

saveRDS(merged, file.path(DATA, "03_merged_qc.rds"))
msg("wrote", file.path(DATA, "03_merged_qc.rds"))
