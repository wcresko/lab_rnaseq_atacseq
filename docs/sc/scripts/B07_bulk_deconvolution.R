# B07_bulk_deconvolution.R - cell-type proportions in bulk samples, estimated
# from the annotated single-cell object (MuSiC by default, BayesPrism optional).
#
# In plain words:
#   A bulk library is a mixture of cell types. With a single-cell reference from
#   the same tissue (06_annotated.rds, with cell-type labels), deconvolution
#   estimates what fraction of each bulk sample came from each cell type. That
#   lets composition effects seen in a handful of 10x samples be tested across
#   many cheap bulk samples, including the lab's older bulk data (BULK_DECONV_EXTRA).
#   The proportions then get the same propeller-style test as step 08.
#
# In:  ${BULK_DATA}/B04_dds.rds (counts), BULK_DECONV_REF (06_annotated.rds),
#      optional BULK_DECONV_EXTRA (genes x samples TSV with a header row)
# Out: ${BULK_DATA}/B07_deconv.rds, ${BULK_OUT}/B07_deconv/ (proportions.tsv,
#      proportions_barplot.pdf, propeller_proportions.tsv when the design allows)
# Config: BULK_DECONV_METHOD music | bayesprism, DE_* design for the test

source("wf_common.R")
BULK_DATA <- ev("BULK_DATA", file.path(WORK, "analysis", "bulk", "data"))
BULK_OUT  <- ev("BULK_OUT",  file.path(WORK, "analysis", "bulk", "output"))
od <- file.path(BULK_OUT, "B07_deconv"); dir.create(od, recursive = TRUE, showWarnings = FALSE)
method <- tolower(ev("BULK_DECONV_METHOD", "music"))
ref <- readRDS(ev("BULK_DECONV_REF", file.path(DATA, "06_annotated.rds")))
b <- readRDS(file.path(BULK_DATA, "B04_dds.rds"))
bulk <- b$counts
extra <- ev("BULK_DECONV_EXTRA")
if (nzchar(extra) && file.exists(extra)) {
  e <- as.matrix(read.delim(extra, row.names = 1, check.names = FALSE))
  g <- intersect(rownames(bulk), rownames(e)); bulk <- cbind(bulk[g, ], e[g, ]); msg("added", ncol(e), "extra bulk samples from", extra)
}
if (!"celltype" %in% colnames(ref@meta.data) || all(grepl("^C[0-9]+$", ref$celltype)))
  msg("WARNING: the reference has no cell-type labels (CELLTYPE_MAP not applied) - proportions are per cluster")
genes <- intersect(rownames(bulk), rownames(ref)); bulk <- bulk[genes, , drop = FALSE]
sc_counts <- LayerData(JoinLayers(ref), layer = "counts")[genes, ]
props <- NULL
if (method == "music" && has_pkg("MuSiC")) {
  suppressPackageStartupMessages({ library(MuSiC); library(SingleCellExperiment) })
  sce <- SingleCellExperiment(assays = list(counts = sc_counts),
                              colData = data.frame(celltype = ref$celltype, sample = ref$sample))
  est <- music_prop(bulk.mtx = round(bulk), sc.sce = sce, clusters = "celltype", samples = "sample", verbose = FALSE)
  props <- est$Est.prop.weighted
} else if (method == "bayesprism" && has_pkg("BayesPrism")) {
  suppressPackageStartupMessages(library(BayesPrism))
  sc_t <- t(as.matrix(sc_counts))
  pr <- new.prism(reference = sc_t, mixture = t(round(bulk)), input.type = "count.matrix",
                  cell.type.labels = ref$celltype, cell.state.labels = ref$celltype, key = NULL)
  bp <- run.prism(prism = pr, n.cores = max(1, as.integer(Sys.getenv("SLURM_CPUS_PER_TASK", 4))))
  props <- get.fraction(bp, which.theta = "final", state.or.type = "type")
} else stop("BULK_DECONV_METHOD=", method, " but its package is not installed (MuSiC: remotes::install_github('xuranw/MuSiC'); BayesPrism: 'Danko-Lab/BayesPrism/BayesPrism')")
props <- as.data.frame(props); write_tsv(round(props, 4), file.path(od, "proportions.tsv"), rownames_as = "sample")
safe_plot({
  pd <- as.data.frame(as.table(as.matrix(props))); names(pd) <- c("sample", "celltype", "proportion")
  save_plot(ggplot(pd, aes(sample, proportion, fill = celltype)) + geom_col() + theme_bw() +
              theme(axis.text.x = element_text(angle = 45, hjust = 1)) + ggtitle(paste("Estimated cell-type proportions (", method, ")")),
            file.path(od, "proportions_barplot.pdf"), w = max(7, 0.4 * nrow(props)), h = 6)
})
# test proportions between the levels of DE_FACTOR, for the samples in samples_bulk.tsv
st <- read_samples(ev("BULK_SAMPLES_TSV")); ds <- design_spec(st)
cd <- ds$coldata[intersect(rownames(props), ds$coldata$sample_id), , drop = FALSE]
if (nrow(cd) >= 4 && has_pkg("speckle") && check_design(cd, ds$factor, min_reps = 2, label = "B07")) safe_plot({
  p <- as.matrix(props[rownames(cd), ]); lg <- log((p + 1e-4) / (1 - p + 1e-4))
  mm <- model.matrix(ds$formula, data = cd); fit <- limma::eBayes(limma::lmFit(t(lg), mm))
  tt <- limma::topTable(fit, coef = ncol(mm), n = Inf); tt <- cbind(celltype = rownames(tt), tt)
  write_tsv(tt, file.path(od, "propeller_proportions.tsv"))
  msg(sum(tt$adj.P.Val < 0.05), "cell types differ in proportion at FDR<0.05")
})
saveRDS(list(proportions = props, method = method, genes = length(genes)), file.path(BULK_DATA, "B07_deconv.rds"))
msg("wrote", file.path(BULK_DATA, "B07_deconv.rds"))
