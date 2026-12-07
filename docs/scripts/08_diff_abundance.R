# 08_diff_abundance.R — neighborhood differential abundance with miloR.
# (Module 08.) In: ${DATA}/06_annotated.rds
# Out: ${DATA}/08_milo.rds, plots/tables in ${OUT}/08_da/

source("wf_common.R")
suppressPackageStartupMessages({ library(miloR); library(SingleCellExperiment) })
od  <- outdir("08_da")
obj <- readRDS(file.path(DATA, "06_annotated.rds"))
st  <- read_samples()
n_pcs <- evn("N_PCS", 30)

cond <- st |> distinct(sample_id, condition)
if (nlevels(factor(cond$condition)) < 2 || any(table(cond$condition) < 2)) {
  msg("SKIPPING differential abundance: need 2 conditions with >=2 replicates")
  saveRDS(NULL, file.path(DATA, "08_milo.rds")); quit(save = "no")
}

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
design_df <- as.data.frame(colData(milo)) |>
  distinct(sample, condition)
rownames(design_df) <- design_df$sample
da <- testNhoods(milo, design = ~ condition, design.df = design_df,
                 fdr.weighting = "graph-overlap")
da <- annotateNhoods(milo, da, coldata_col = "celltype")

write.table(da[order(da$SpatialFDR), ], file.path(od, "da_results.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
milo <- buildNhoodGraph(milo)
save_plot(plotNhoodGraphDA(milo, da, alpha = 0.1),
          file.path(od, "nhood_graph_DA.pdf"), w = 9, h = 8)
save_plot(plotDAbeeswarm(da, group.by = "celltype"),
          file.path(od, "da_beeswarm_by_celltype.pdf"), w = 8, h = 10)
msg(sum(da$SpatialFDR < 0.1, na.rm = TRUE), "neighborhoods at SpatialFDR<0.1")

saveRDS(list(milo = milo, da = da), file.path(DATA, "08_milo.rds"))
msg("wrote", file.path(DATA, "08_milo.rds"))
