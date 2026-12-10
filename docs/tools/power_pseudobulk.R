# tools/power_pseudobulk.R - before sequencing: how many samples, cells and reads?
#
# In plain words:
#   Three questions a design has to answer before tissue is dissociated: how
#   many replicates to detect a given fold change in pseudobulk DE, how many
#   cells per sample so that each cell type has enough for pseudobulk, and
#   whether a pilot's sequencing is saturated. This tool answers them from
#   simple models (negative-binomial power by simulation; the Poisson sampling
#   of cell types; the saturation curve from a Cell Ranger metrics file) so the
#   numbers come from the lab's own pilots, not from a rule of thumb.
#
# Usage:
#   Rscript tools/power_pseudobulk.R de   [--lfc 1 --disp 0.1 --reps 2,3,4,6 --depth 1e6 --n_genes 2000]
#   Rscript tools/power_pseudobulk.R cells [--props 0.3,0.2,0.1,0.05,0.02 --min_cells 10 --cells 2000,5000,8000,12000]
#   Rscript tools/power_pseudobulk.R saturation <metrics_summary.csv or ${COUNTS}>
#   Rscript tools/power_pseudobulk.R pilot    (uses ${DATA}/07_dds.rds: dispersion and cell-type proportions from your own data)
#   Rscript tools/power_pseudobulk.R atlas --from-atlas <06_annotated.rds> [--min_cells 10 --cells 2000,5000,8000,12000]
#       (cell-type proportions from a finished atlas of the same tissue, e.g. the lab's pipefish or
#        stickleback object: how many cells per sample before every type has PB_MIN_CELLS cells)
# Where the answers go: learn/design#power and the "Planning" section of the SC Steps page.
setwd(file.path(dirname(sub("--file=", "", grep("--file=", commandArgs(), value = TRUE))), "..", "scripts"))
source("wf_common.R")
a <- commandArgs(trailingOnly = TRUE); mode <- a[1]
opt <- function(k, d) { i <- which(a == paste0("--", k)); if (length(i)) a[i + 1] else d }
nums <- function(x) as.numeric(strsplit(x, ",")[[1]])
if (is.na(mode)) stop("mode: de | cells | saturation | pilot | atlas")

power_de <- function(reps, lfc, disp, n_genes, depth, n_sim = 200, alpha = 0.05) {
  # two groups, `reps` samples each; NB counts with mean from a lognormal gene-mean distribution
  suppressPackageStartupMessages(library(DESeq2))
  set.seed(SEED); mu <- exp(rnorm(n_genes, log(depth / n_genes), 1.2)); de_genes <- seq_len(round(n_genes * 0.1))
  hits <- 0; tested <- 0
  for (s in seq_len(max(1, round(n_sim / n_genes * 50)))) {
    cd <- data.frame(g = factor(rep(c("a", "b"), each = reps)))
    m <- sapply(seq_len(2 * reps), function(j) { mj <- mu; if (cd$g[j] == "b") mj[de_genes] <- mj[de_genes] * 2^lfc; rnbinom(n_genes, mu = mj, size = 1 / disp) })
    rownames(m) <- paste0("g", seq_len(n_genes))
    dds <- DESeqDataSetFromMatrix(m, cd, ~g); dds <- DESeq(dds, quiet = TRUE); r <- results(dds)
    hits <- hits + sum(r$padj[de_genes] < alpha, na.rm = TRUE); tested <- tested + length(de_genes)
  }
  hits / tested
}
if (mode == "de") {
  reps <- nums(opt("reps", "2,3,4,6")); lfc <- as.numeric(opt("lfc", 1)); disp <- as.numeric(opt("disp", 0.1))
  ng <- as.integer(opt("n_genes", 2000)); depth <- as.numeric(opt("depth", 1e6))
  cat("Pseudobulk DE power: fraction of true", 2^lfc, "x changes found at padj<0.05 (dispersion", disp, ", one cell type,", depth, "counts/sample)\n")
  res <- data.frame(replicates_per_group = reps, power = vapply(reps, function(r) round(power_de(r, lfc, disp, ng, depth), 2), numeric(1)))
  print(res); cat("\nDispersion 0.05 = tight lab clones; 0.1 = typical; 0.3 = wild-caught animals. Rerun with --disp from `pilot`.\n")
} else if (mode == "cells") {
  props <- nums(opt("props", "0.3,0.2,0.1,0.05,0.02,0.01")); minc <- as.integer(opt("min_cells", 10)); cells <- nums(opt("cells", "2000,5000,8000,12000,20000"))
  cat("Cells per sample needed so each cell type has >=", minc, "cells (PB_MIN_CELLS) with 95% probability\n")
  res <- sapply(cells, function(n) vapply(props, function(p) round(mean(rpois(2000, n * p) >= minc), 2), numeric(1)))
  dimnames(res) <- list(paste0("type at ", props * 100, "%"), paste0(cells, " cells")); print(res)
  cat("\nRule: the rarest type you must test sets the cell number. Below ~2% of cells, plan enrichment (FACS) or more samples rather than more cells.\n")
} else if (mode == "saturation") {
  f <- a[2]; files <- if (dir.exists(f)) list.files(f, "metrics_summary.csv", recursive = TRUE, full.names = TRUE) else f
  rows <- bind_rows(lapply(files, function(x) { m <- read.csv(x, check.names = FALSE); data.frame(sample = basename(dirname(dirname(x))),
    reads_per_cell = as.numeric(gsub("[^0-9.]", "", m[["Mean Reads per Cell"]])), saturation = as.numeric(gsub("[^0-9.]", "", m[["Sequencing Saturation"]])) / 100,
    median_genes = as.numeric(gsub("[^0-9.]", "", m[["Median Genes per Cell"]]))) }))
  # saturation s = 1 - exp(-k * reads): genes detected at 2x depth ~ current * (1 - s_2x)/(1 - s) ... report the simple projection
  rows$k <- -log(1 - rows$saturation) / rows$reads_per_cell
  rows$saturation_at_2x_reads <- round(1 - exp(-rows$k * 2 * rows$reads_per_cell), 3)
  rows$extra_genes_pct_at_2x <- round(100 * (log(2 * rows$reads_per_cell) - log(rows$reads_per_cell)) / log(rows$reads_per_cell) * (1 - rows$saturation) * 3, 1)
  print(rows[, c("sample", "reads_per_cell", "saturation", "median_genes", "saturation_at_2x_reads", "extra_genes_pct_at_2x")])
  cat("\nAbove ~0.7 saturation, doubling reads adds few genes: spend on samples, not depth.\n")
} else if (mode == "pilot") {
  pb <- readRDS(file.path(DATA, "07_dds.rds")); suppressPackageStartupMessages(library(DESeq2))
  dds <- pb$dds_all; if (is.null(dispersions(dds))) { dds <- estimateSizeFactors(dds); dds <- estimateDispersions(dds, quiet = TRUE) }
  d <- dispersions(dds); cat("Dispersion from your pseudobulk (07): median", round(median(d, na.rm = TRUE), 3), "; use --disp", round(median(d, na.rm = TRUE), 3), "with mode de\n")
  obj <- readRDS(file.path(DATA, "06_annotated.rds")); p <- sort(prop.table(table(obj$celltype)), decreasing = TRUE)
  cat("Cell-type proportions from your data (06): use with mode cells --props", paste(round(p, 3), collapse = ","), "\n")
} else if (mode == "atlas") {
  f <- opt("from-atlas", ""); if (!nzchar(f) || !file.exists(f)) stop("atlas mode needs --from-atlas <annotated .rds>")
  obj <- readRDS(f); lab <- if ("celltype" %in% colnames(obj@meta.data)) obj$celltype else as.character(Idents(obj))
  p <- sort(prop.table(table(lab)), decreasing = TRUE); min_cells <- as.numeric(opt("min_cells", 10))
  cells <- nums(opt("cells", "2000,5000,8000,12000,20000"))
  cat("Cell-type proportions in", basename(f), "(", length(p), "types; rarest", names(p)[length(p)], "=", round(100 * p[length(p)], 2), "%)\n")
  rows <- data.frame(cells_per_sample = cells)
  rows$types_with_min_cells <- vapply(cells, function(n) sum(cells_ok <- (p * n >= min_cells)), numeric(1))
  rows$prob_rarest_has_min <- vapply(cells, function(n) round(1 - ppois(min_cells - 1, p[length(p)] * n), 3), numeric(1))
  rows$cells_needed_for_rarest <- ceiling(min_cells / p[length(p)])
  print(rows, row.names = FALSE)
  cat("\nColumns: types with >=", min_cells, "expected cells (PB_MIN_CELLS) | probability the rarest type reaches it | cells per sample for the rarest type.\n")
  write.table(data.frame(celltype = names(p), proportion = round(as.numeric(p), 4)), "atlas_proportions.tsv", sep = "\t", quote = FALSE, row.names = FALSE)
  cat("Proportions written to atlas_proportions.tsv (use with mode cells --props).\n")
} else stop("mode: de | cells | saturation | pilot | atlas")
