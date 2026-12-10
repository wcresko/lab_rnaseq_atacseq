# 03_qc_merge.R — load each sample's Cell Ranger counts, QC, merge.
# (Workshop Module 01, adapted for own data / non-model species.)
#
# In plain words:
#   The first R step. It loads each sample's counts, removes droplets that are
#   empty, dying or contaminated with free-floating RNA, and joins the samples
#   into one object. Everything downstream inherits the cells kept here, so look
#   at the QC plots before trusting later results.
#
# In:  ${COUNTS}/<sample_id>/outs/filtered_feature_bc_matrix/ (+ raw_feature_bc_matrix/)
# Out: ${DATA}/03_merged_qc.rds, QC plots + qc_summary.tsv + qc_thresholds.tsv
#      in ${OUT}/03_qc/
#
# Options (config.sh):
#   CELL_CALLING  cellranger (default) | emptydrops  — re-call cells from the raw
#                 matrix with DropletUtils::emptyDrops. Knee plots are drawn either way.
#   SOUPX / SOUPX_CONTAMINATION / SOUPX_FORCE_MANUAL — ambient RNA correction with a
#                 manual contamination fallback when autoEstCont fails.
#   QC_MODE       fixed | mad | both — fixed QC_* thresholds, per-sample adaptive
#                 (median +/- QC_MADS MADs on log counts, log genes and %mito), or both.
#   MITO_PATTERN / MITO_GENES_FILE, RIBO_PATTERN — mito and ribosomal fractions.
#   QC_MAX_COUNTS — max UMIs per cell (0 = off; the lab's papers used 1e5).
#   STRESS_GENES_TSV — dissociation-stress gene list (this species): a stress
#                 score per cell (AddModuleScore), summarised per sample.
#   SEX_GENES_TSV — sex<TAB>gene: per-sample sex check against the sample sheet
#                 (column `sex` when present) from the mean expression of each
#                 sex's genes; catches sample swaps and mixed pools.

source("wf_common.R")
od <- outdir("03_qc")
st <- read_samples()

min_feat <- evn("QC_MIN_FEATURES", 300)
max_feat <- evn("QC_MAX_FEATURES", 0)       # 0 = no cap
max_mt   <- evn("QC_MAX_MT", 0)             # 0 = skip mito filter
max_counts <- evn("QC_MAX_COUNTS", 0)       # 0 = no cap
stress_file <- ev("STRESS_GENES_TSV"); sex_file <- ev("SEX_GENES_TSV")
mito_pat <- ev("MITO_PATTERN")
mito_file <- ev("MITO_GENES_FILE")
ribo_pat <- ev("RIBO_PATTERN", "^RP[SL]\\d")
qc_mode  <- tolower(ev("QC_MODE", "fixed"))
n_mads   <- evn("QC_MADS", 3)
calling  <- tolower(ev("CELL_CALLING", "cellranger"))
ed_fdr   <- evn("EMPTYDROPS_FDR", 0.01)
ed_lower <- evn("EMPTYDROPS_LOWER", 100)

ambient   <- tolower(ev("AMBIENT", if (evn("SOUPX", 0) == 1) "soupx" else "none"))   # soupx | cellbender | none
use_soupx <- ambient == "soupx"
soupx_rho <- ev("SOUPX_CONTAMINATION")
soupx_force_manual <- evn("SOUPX_FORCE_MANUAL", 0) == 1
if (use_soupx) suppressPackageStartupMessages(library(SoupX))
has_droplet <- has_pkg("DropletUtils")
if (calling == "emptydrops" && !has_droplet) {
  msg("CELL_CALLING=emptydrops needs DropletUtils; using cellranger calls"); calling <- "cellranger"
}
test_mode  <- evn("TEST_MODE", 0) == 1
test_cells <- evn("TEST_CELLS", 500)

# MAD-based outlier flag (the scuttle::isOutlier idea, kept dependency-free)
is_outlier <- function(x, nmads = 3, type = c("both", "lower", "higher"), log = FALSE) {
  type <- match.arg(type); if (log) x <- log10(x + 1)
  m <- median(x, na.rm = TRUE); d <- mad(x, na.rm = TRUE)
  lo <- m - nmads * d; hi <- m + nmads * d
  out <- switch(type, both = x < lo | x > hi, lower = x < lo, higher = x > hi)
  attr(out, "thresholds") <- if (log) 10^c(lo, hi) - 1 else c(lo, hi)
  out
}

objs <- list(); qc_rows <- list(); thr_rows <- list(); knee_rows <- list()
for (i in seq_len(nrow(st))) {
  sid <- st$sample_id[i]
  msg("loading", sid)
  outs <- file.path(COUNTS, sid, "outs")
  mtx  <- Read10X(file.path(outs, "filtered_feature_bc_matrix"))
  if (ambient == "cellbender") {
    # counts with ambient removed by CellBender (03a_cellbender.sbatch, GPU); its own cell
    # calls, restricted to the droplets Cell Ranger also called so the knee logic still holds
    cb <- file.path(COUNTS, sid, "cellbender", "cellbender_filtered_seurat.h5")
    if (file.exists(cb)) {
      cbm <- Read10X_h5(cb); if (is.list(cbm)) cbm <- cbm[[1]]
      keep <- intersect(colnames(cbm), colnames(mtx))
      msg(sid, ": CellBender matrix", ncol(cbm), "cells;", length(keep), "shared with Cell Ranger calls;",
          round(100 * (1 - sum(cbm[, keep]) / sum(mtx[, keep])), 1), "% of counts removed as ambient")
      mtx <- cbm[, keep]
      thr_rows[[paste0(sid, "_cellbender")]] <- data.frame(sample = sid, metric = "cellbender_removed_frac", lower = NA,
                                                           upper = round(1 - sum(cbm[, keep]) / sum(mtx[, keep]), 4), mode = "cellbender")
    } else msg(sid, ": AMBIENT=cellbender but", cb, "is missing (run 03a_cellbender.sbatch) - using Cell Ranger counts")
  }
  raw_dir <- file.path(outs, "raw_feature_bc_matrix")
  raw <- if (dir.exists(raw_dir)) Read10X(raw_dir) else NULL

  # ---- knee plot and optional emptyDrops re-calling ---------------------------
  if (!is.null(raw) && has_droplet) {
    br <- DropletUtils::barcodeRanks(raw)
    kd <- data.frame(rank = br$rank, total = br$total)
    kd <- kd[order(kd$rank), ]; kd <- kd[!duplicated(kd$rank), ]
    knee_rows[[sid]] <- data.frame(sample = sid, kd,
                                   knee = S4Vectors::metadata(br)$knee,
                                   inflection = S4Vectors::metadata(br)$inflection,
                                   cellranger_cells = ncol(mtx))
    if (calling == "emptydrops") {
      set.seed(SEED)
      ed <- DropletUtils::emptyDrops(raw, lower = ed_lower, niters = 10000)
      keep_bc <- rownames(ed)[!is.na(ed$FDR) & ed$FDR <= ed_fdr]
      msg(sid, ": emptyDrops called", length(keep_bc), "cells (Cell Ranger:", ncol(mtx), ")")
      mtx <- raw[, keep_bc, drop = FALSE]
    }
  } else if (is.null(raw)) msg(sid, ": no raw_feature_bc_matrix - knee plot and emptyDrops skipped")

  # ---- optional ambient-RNA correction (SOUPX=1) ------------------------------
  # SoupX estimates the ambient profile from the raw (all-droplets) matrix using
  # Cell Ranger's graph clusters. autoEstCont often fails on samples with few
  # distinct cell types; then SOUPX_CONTAMINATION (a fraction, e.g. 0.1) is used
  # as a manual estimate, or counts are left uncorrected with a loud message.
  if (use_soupx) {
    mtx <- tryCatch({
      if (is.null(raw)) stop("raw_feature_bc_matrix missing")
      cl  <- read.csv(file.path(outs, "analysis", "clustering",
                                "gene_expression_graphclust", "clusters.csv"))
      cl  <- cl[cl$Barcode %in% colnames(mtx), ]
      make_channel <- function() {
        scl <- SoupChannel(raw, mtx); setClusters(scl, setNames(cl$Cluster, cl$Barcode))
      }
      scl <- make_channel(); rho_used <- NA
      if (!soupx_force_manual) {
        fit <- tryCatch(autoEstCont(scl, doPlot = FALSE), error = function(e) {
          msg(sid, "autoEstCont FAILED:", conditionMessage(e)); NULL })
        if (!is.null(fit)) { scl <- fit; rho_used <- scl$fit$rhoEst }
      }
      if (is.na(rho_used)) {
        if (!nzchar(soupx_rho)) stop("autoEstCont failed and SOUPX_CONTAMINATION is unset")
        scl <- setContaminationFraction(make_channel(), as.numeric(soupx_rho))
        rho_used <- as.numeric(soupx_rho)
        msg(sid, "SoupX using MANUAL contamination fraction", rho_used)
      } else msg(sid, "SoupX contamination estimate:", round(100 * rho_used, 1), "%")
      thr_rows[[paste0(sid, "_soupx")]] <- data.frame(sample = sid, metric = "soupx_rho",
                                                      lower = NA, upper = rho_used, mode = "soupx")
      adjustCounts(scl, roundToInt = TRUE)
    }, error = function(e) {
      msg("SoupX FAILED for", sid, "- using UNCORRECTED counts:", conditionMessage(e)); mtx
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
  if (all(obj$percent.mt == 0)) cat(
    "\n!!!! percent.mt is 0 for every cell in", sid, "!!!!\n",
    "!!!! No mito genes matched. Set MITO_PATTERN or MITO_GENES_FILE (tools/find_mito_genes.sh),\n",
    "!!!! otherwise damaged cells are not being filtered.\n\n")
  # ribosomal fraction and complexity (genes per UMI): extra QC views
  obj$percent.ribo <- if (nzchar(ribo_pat)) PercentageFeatureSet(obj, pattern = ribo_pat) else 0
  obj$log10GenesPerUMI <- log10(obj$nFeature_RNA) / log10(obj$nCount_RNA)

  # ---- thresholds: fixed, per-sample MAD, or both ------------------------------
  n0 <- ncol(obj)
  keep_fixed <- obj$nFeature_RNA >= min_feat
  if (max_feat > 0) keep_fixed <- keep_fixed & obj$nFeature_RNA <= max_feat
  if (max_mt   > 0) keep_fixed <- keep_fixed & obj$percent.mt   <= max_mt
  if (max_counts > 0) keep_fixed <- keep_fixed & obj$nCount_RNA <= max_counts
  thr_rows[[paste0(sid, "_fixed")]] <- data.frame(sample = sid,
    metric = c("nFeature_RNA", "percent.mt", "nCount_RNA"), lower = c(min_feat, NA, NA),
    upper = c(ifelse(max_feat > 0, max_feat, NA), ifelse(max_mt > 0, max_mt, NA), ifelse(max_counts > 0, max_counts, NA)), mode = "fixed")

  o_umi  <- is_outlier(obj$nCount_RNA,   n_mads, "lower",  log = TRUE)
  o_gene <- is_outlier(obj$nFeature_RNA, n_mads, "lower",  log = TRUE)
  o_mt   <- if (any(obj$percent.mt > 0)) is_outlier(obj$percent.mt, n_mads, "higher") else rep(FALSE, ncol(obj))
  keep_mad <- !(o_umi | o_gene | o_mt)
  thr_rows[[paste0(sid, "_mad")]] <- data.frame(sample = sid,
    metric = c("nCount_RNA", "nFeature_RNA", "percent.mt"),
    lower = c(attr(o_umi, "thresholds")[1], attr(o_gene, "thresholds")[1], NA),
    upper = c(NA, NA, if (is.null(attr(o_mt, "thresholds"))) NA else attr(o_mt, "thresholds")[2]),
    mode = "mad")

  keep <- switch(qc_mode, fixed = keep_fixed, mad = keep_mad, both = keep_fixed & keep_mad,
                 stop("QC_MODE must be fixed, mad or both"))
  msg(sid, ": cells", n0, "| pass fixed", sum(keep_fixed), "| pass mad", sum(keep_mad),
      "| kept (", qc_mode, ")", sum(keep))
  obj$qc_pass_fixed <- keep_fixed; obj$qc_pass_mad <- keep_mad
  obj <- obj[, keep]
  if (test_mode && ncol(obj) > test_cells) {
    set.seed(SEED)
    obj <- obj[, sample(colnames(obj), test_cells)]
    msg("TEST_MODE: subsampled", sid, "to", test_cells, "cells")
  }
  qc_rows[[sid]] <- data.frame(sample = sid, cells_loaded = n0,
                               pass_fixed = sum(keep_fixed), pass_mad = sum(keep_mad),
                               cells_kept = ncol(obj), qc_mode = qc_mode,
                               median_genes = median(obj$nFeature_RNA),
                               median_umis  = median(obj$nCount_RNA),
                               median_pct_mt = round(median(obj$percent.mt), 2),
                               median_pct_ribo = round(median(obj$percent.ribo), 2),
                               median_complexity = round(median(obj$log10GenesPerUMI), 3))
  objs[[sid]] <- obj
}

merged <- if (length(objs) > 1) merge(objs[[1]], objs[-1]) else objs[[1]]

# ---- dissociation-stress score (van den Brink 2017 genes through orthologs) --------
if (nzchar(stress_file) && file.exists(stress_file)) safe_plot({
  sg <- intersect(trimws(readLines(stress_file)), rownames(merged)); sg <- sg[nzchar(sg)]
  if (length(sg) >= 5) {
    tmp <- NormalizeData(merged, verbose = FALSE)
    tmp <- AddModuleScore(tmp, features = list(sg), name = "stress", seed = SEED)
    merged$stress_score <- tmp$stress1
    ss <- merged@meta.data |> group_by(sample) |>
      summarise(median_stress = round(median(stress_score), 3), frac_high = round(mean(stress_score > quantile(stress_score, 0.9)), 3), .groups = "drop")
    write_tsv(ss, file.path(od, "stress_score_by_sample.tsv")); print(ss)
    save_plot(VlnPlot(merged, "stress_score", group.by = "sample", pt.size = 0) + ggtitle(paste("Dissociation-stress score (", length(sg), "genes)")),
              file.path(od, "stress_score_by_sample.pdf"), w = 8, h = 5)
    msg("stress score from", length(sg), "genes; a sample far above the others was handled roughly (or slowly)")
  } else msg("STRESS_GENES_TSV: fewer than 5 genes found in the matrix - score skipped")
})
# ---- sex check per sample (sex<TAB>gene) ------------------------------------------
if (nzchar(sex_file) && file.exists(sex_file)) safe_plot({
  sx <- read.delim(sex_file, header = TRUE, stringsAsFactors = FALSE); names(sx)[1:2] <- c("sex", "gene")
  sx <- sx[sx$gene %in% rownames(merged), ]
  if (nrow(sx)) {
    m <- LayerData(JoinLayers(merged), layer = "counts"); cpm <- t(t(m[unique(sx$gene), , drop = FALSE]) / Matrix::colSums(m)) * 1e4
    rows <- lapply(split(sx$gene, sx$sex), function(g) tapply(Matrix::colMeans(cpm[g, , drop = FALSE]), merged$sample, mean))
    tab <- as.data.frame(do.call(cbind, rows)); tab <- cbind(sample = rownames(tab), round(tab, 3))
    tab$inferred_sex <- names(rows)[max.col(as.matrix(tab[, names(rows), drop = FALSE]))]
    if ("sex" %in% names(st)) { tab$sheet_sex <- st$sex[match(tab$sample, st$sample_id)]
      tab$agrees <- tolower(tab$sheet_sex) == tolower(tab$inferred_sex)
      if (any(!tab$agrees, na.rm = TRUE)) cat("\n!!!! sex check: inferred sex disagrees with the sample sheet for", paste(tab$sample[!tab$agrees], collapse = ", "), "!!!!\n\n") }
    write_tsv(tab, file.path(od, "sex_check_by_sample.tsv")); print(tab)
  }
})

# QC plots (inspect these, tighten QC_* in config.sh, delete the checkpoint,
# and resubmit run_R_steps.sbatch for a second pass)
p1 <- VlnPlot(merged, c("nFeature_RNA", "nCount_RNA", "percent.mt", "percent.ribo"),
              group.by = "sample", pt.size = 0, ncol = 4)
save_plot(p1, file.path(od, "qc_violin_by_sample.pdf"), w = 16, h = 5)
p2 <- ggplot(merged@meta.data, aes(nCount_RNA, nFeature_RNA, colour = percent.mt)) +
  geom_point(size = 0.3) + scale_x_log10() + scale_y_log10() +
  facet_wrap(~sample) + theme_bw()
save_plot(p2, file.path(od, "qc_scatter_by_sample.pdf"), w = 12, h = 9)
p3 <- ggplot(merged@meta.data, aes(log10GenesPerUMI, fill = sample)) +
  geom_density(alpha = 0.3) + theme_bw() + ggtitle("Complexity (log10 genes per UMI)")
save_plot(p3, file.path(od, "qc_complexity_by_sample.pdf"), w = 8, h = 5)

if (length(knee_rows)) {
  kd <- bind_rows(knee_rows)
  pk <- ggplot(kd, aes(rank, total)) + geom_line() + scale_x_log10() + scale_y_log10() +
    geom_hline(aes(yintercept = knee), linetype = 2, colour = "red") +
    geom_hline(aes(yintercept = inflection), linetype = 3, colour = "blue") +
    geom_vline(aes(xintercept = cellranger_cells), colour = "darkgreen") +
    facet_wrap(~sample) + theme_bw() +
    labs(x = "Barcode rank", y = "Total UMIs",
         title = "Barcode rank (knee) plots: red = knee, blue = inflection, green = Cell Ranger cell count")
  save_plot(pk, file.path(od, "barcode_rank_knee_by_sample.pdf"), w = 12, h = 9)
  write_tsv(distinct(kd, sample, knee, inflection, cellranger_cells),
            file.path(od, "knee_summary.tsv"))
}

qc <- bind_rows(qc_rows)
write_tsv(qc, file.path(od, "qc_summary.tsv"))
write_tsv(bind_rows(thr_rows), file.path(od, "qc_thresholds.tsv"))
print(qc)

saveRDS(merged, file.path(DATA, "03_merged_qc.rds"))
msg("wrote", file.path(DATA, "03_merged_qc.rds"))
