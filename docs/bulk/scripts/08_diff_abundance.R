# 08_diff_abundance.R — differential abundance: miloR neighbourhoods (Module 08)
# plus propeller (speckle) at the cell-type level when PROPELLER=1.
#
# In plain words:
#   Do conditions differ in how many cells of each kind they contain? Two
#   complementary tests: propeller on cell-type proportions and miloR on small
#   neighbourhoods of the graph, which can find shifts inside a cell type.
#
# In: ${DATA}/06_annotated.rds   Out: ${DATA}/08_milo.rds, plots/tables in ${OUT}/08_da/
# Design: DE_DESIGN / DE_FACTOR / DE_REFERENCE from config.sh (as in 07).

source("wf_common.R")
suppressPackageStartupMessages({ library(miloR); library(SingleCellExperiment) })
od  <- outdir("08_da")
obj <- readRDS(file.path(DATA, "06_annotated.rds"))
st  <- read_samples()
n_pcs <- evn("N_PCS", 30)
do_prop <- evn("PROPELLER", 1) == 1

ds <- design_spec(st); f <- ds$factor; coldata <- ds$coldata
design_ok <- check_design(coldata, f, min_reps = 2, label = "08")
if (!design_ok) {
  msg("SKIPPING differential abundance: every level of", f, "needs >= 2 samples")
  saveRDS(NULL, file.path(DATA, "08_milo.rds")); quit(save = "no")
}

# ---- cell-type composition: propeller --------------------------------------------
# "Does this cell type change in proportion?" tested per cell type with samples
# as replicates (logit-transformed proportions, moderated t / F test). The
# complement of miloR, which works on neighbourhoods and is cluster-free.
prop_tab <- as.data.frame.matrix(table(obj$celltype, obj$sample))
write_tsv(prop_tab, file.path(od, "celltype_counts_by_sample.tsv"), rownames_as = "celltype")
pt <- sweep(as.matrix(prop_tab), 2, colSums(prop_tab), "/")
write_tsv(as.data.frame(round(pt, 4)), file.path(od, "celltype_proportions_by_sample.tsv"), rownames_as = "celltype")
safe_plot({
  pd <- as.data.frame(as.table(pt)); names(pd) <- c("celltype", "sample", "proportion")
  pd[[f]] <- as.character(coldata[as.character(pd$sample), f])
  save_plot(ggplot(pd, aes(.data[[f]], proportion, colour = .data[[f]])) +
              geom_boxplot(outlier.shape = NA) + geom_jitter(width = 0.15) +
              facet_wrap(~celltype, scales = "free_y") + theme_bw() + theme(legend.position = "none") +
              ggtitle("Cell-type proportions per sample"),
            file.path(od, "celltype_proportions_boxplot.pdf"), w = 14, h = 10)
})
if (do_prop && has_pkg("speckle")) safe_plot({
  grp <- as.character(coldata[obj$sample, f])
  pr <- speckle::propeller(clusters = obj$celltype, sample = obj$sample, group = grp, transform = "logit")
  pr <- cbind(celltype = rownames(pr), pr)
  write_tsv(pr, file.path(od, "propeller_celltype_composition.tsv"))
  msg(sum(pr$FDR < 0.05), "cell types change in proportion at FDR<0.05 (propeller)")
})

# ---- miloR neighbourhoods -----------------------------------------------------------
sce  <- as.SingleCellExperiment(obj)
milo <- Milo(sce)
milo <- buildGraph(milo, k = 30, d = n_pcs, reduced.dim = "HARMONY")
# refinement_scheme="graph" + fdr.weighting="graph-overlap" is the current
# miloR fast path (replaces the deprecated calcNhoodDistance route).
milo <- makeNhoods(milo, prop = 0.1, k = 30, d = n_pcs,
                   refined = TRUE, refinement_scheme = "graph",
                   reduced_dims = "HARMONY")
save_plot(plotNhoodSizeHist(milo), file.path(od, "nhood_size_hist.pdf"), w = 7, h = 5)

milo <- countCells(milo, meta.data = as.data.frame(colData(milo)),
                   samples = "sample")
design_df <- coldata[colnames(nhoodCounts(milo)), , drop = FALSE]
design_df$sample <- design_df$sample_id
rownames(design_df) <- design_df$sample
da_all <- list()
for (con in ds$contrasts) {
  alt <- con[1]; ref <- con[2]
  # Relevel so `ref` is the reference level; the coefficient "<factor><alt>" is
  # then the alt-vs-ref effect, named explicitly via model.contrasts so that
  # designs with >2 levels or extra terms test the right thing.
  dd <- design_df; dd[[f]] <- relevel(factor(dd[[f]]), ref = ref)
  da <- testNhoods(milo, design = ds$formula, design.df = dd,
                   model.contrasts = paste0(f, alt),
                   fdr.weighting = "graph-overlap")
  da <- annotateNhoods(milo, da, coldata_col = "celltype")
  da$contrast <- paste0(alt, "_vs_", ref)
  da_all[[da$contrast[1]]] <- da
  write_tsv(da[order(da$SpatialFDR), ], file.path(od, paste0("da_results_", alt, "_vs_", ref, ".tsv")))
  msg(alt, "vs", ref, ":", sum(da$SpatialFDR < 0.1, na.rm = TRUE), "neighborhoods at SpatialFDR<0.1")
}
da <- da_all[[1]]
write_tsv(da[order(da$SpatialFDR), ], file.path(od, "da_results.tsv"))
milo <- buildNhoodGraph(milo)
safe_plot(save_plot(plotNhoodGraphDA(milo, da, alpha = 0.1),
                    file.path(od, "nhood_graph_DA.pdf"), w = 9, h = 8))
safe_plot(save_plot(plotDAbeeswarm(da, group.by = "celltype"),
                    file.path(od, "da_beeswarm_by_celltype.pdf"), w = 8, h = 10))

saveRDS(list(milo = milo, da = da, da_all = da_all), file.path(DATA, "08_milo.rds"))
msg("wrote", file.path(DATA, "08_milo.rds"))
