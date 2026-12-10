# 10b_tradeseq.R — which genes change along each slingshot lineage (tradeSeq).
#
# In plain words:
#   For each lineage from step 10, finds the genes whose expression changes
#   along it, so a trajectory becomes a list of genes that switch on and off in
#   order.
#
# Optional: runs from run_R_steps.sbatch when TRADESEQ=1 (slow: GAMs per gene).
# In:  ${DATA}/06_annotated.rds, ${DATA}/10_trajectory.rds (SlingshotDataSet)
# Out: ${DATA}/10b_tradeseq.rds, ${OUT}/10b_tradeseq/
#
# For each of the TRADESEQ_GENES most variable genes a negative-binomial GAM is
# fitted against pseudotime (nknots = 6). associationTest finds genes whose
# expression varies along a lineage; startVsEndTest finds genes that differ
# between the start and the end. Top genes are plotted. Van den Berge et al. 2020.

source("wf_common.R")
if (!has_pkg("tradeSeq")) quit(save = "no")
suppressPackageStartupMessages({ library(tradeSeq); library(slingshot); library(SingleCellExperiment) })
od  <- outdir("10b_tradeseq")
obj <- readRDS(file.path(DATA, "06_annotated.rds"))
sds <- readRDS(file.path(DATA, "10_trajectory.rds"))
n_genes <- evn("TRADESEQ_GENES", 2000)
max_cells <- evn("TRADESEQ_MAX_CELLS", 10000)

if (DefaultAssay(obj) == "SCT") DefaultAssay(obj) <- "RNA"
counts <- LayerData(obj, assay = "RNA", layer = "counts")
pt <- slingPseudotime(sds, na = FALSE); cw <- slingCurveWeights(sds)
stopifnot(identical(rownames(pt), colnames(counts)))

# genes: most variable (from 05) restricted to those expressed in >= 1% of cells
vf <- VariableFeatures(obj)
if (!length(vf)) vf <- rownames(counts)[order(apply(counts, 1, var), decreasing = TRUE)]
vf <- head(vf[Matrix::rowSums(counts[vf, ] > 0) >= 0.01 * ncol(counts)], n_genes)
# cells: subsample for speed, keeping the lineage weights
set.seed(SEED)
cells <- if (ncol(counts) > max_cells) sample(ncol(counts), max_cells) else seq_len(ncol(counts))
msg("tradeSeq on", length(vf), "genes x", length(cells), "cells,", ncol(pt), "lineages")

BPPARAM <- BiocParallel::MulticoreParam(max(1, as.integer(ev("SLURM_CPUS_PER_TASK", "4"))))
sce <- fitGAM(counts = counts[vf, cells], pseudotime = pt[cells, , drop = FALSE],
              cellWeights = cw[cells, , drop = FALSE], nknots = 6, verbose = FALSE,
              parallel = TRUE, BPPARAM = BPPARAM)

asso <- associationTest(sce, lineages = TRUE)
asso$gene <- rownames(asso); asso$padj <- p.adjust(asso$pvalue, "fdr")
asso <- asso[order(asso$pvalue), ]
write_tsv(asso, file.path(od, "association_test.tsv"))
sve <- startVsEndTest(sce, lineages = TRUE)
sve$gene <- rownames(sve); sve$padj <- p.adjust(sve$pvalue, "fdr")
write_tsv(sve[order(sve$pvalue), ], file.path(od, "start_vs_end_test.tsv"))
msg(sum(asso$padj < ALPHA, na.rm = TRUE), "genes associated with pseudotime at FDR <", ALPHA)

# plots: top 6 associated genes
safe_plot({
  top <- head(asso$gene[!is.na(asso$padj)], 6)
  plots <- lapply(top, function(g) plotSmoothers(sce, counts[vf, cells], gene = g) + ggtitle(g))
  save_plot(patchwork::wrap_plots(plots, ncol = 3), file.path(od, "top_genes_smoothers.pdf"), w = 15, h = 8)
})

saveRDS(list(sce = sce, association = asso, start_vs_end = sve, genes = vf),
        file.path(DATA, "10b_tradeseq.rds"))
msg("wrote", file.path(DATA, "10b_tradeseq.rds"))
