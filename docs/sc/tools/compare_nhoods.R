# tools/compare_nhoods.R - are the same neighbourhoods present in two datasets?
# miloR neighbourhood correlation across species or runs (Healey et al. 2026):
# build neighbourhoods on a cross-species object (k 40, d 40, prop 0.3 by
# default), average expression of the top HVGs per neighbourhood per species,
# and correlate neighbourhood profiles between species.
#
# In plain words:
#   Clusters are coarse; neighbourhoods are small, overlapping groups of
#   similar cells. Asking whether each neighbourhood in species A has a
#   correlated neighbourhood in species B is a finer test of conserved cell
#   states than cluster matching, and it shows where the species diverge.
#
# Usage (from scripts/, R env):
#   Rscript ../tools/compare_nhoods.R <cross_integrated.rds> <out_dir> [--k 40 --d 40 --prop 0.3 --hvg 8000 --col species]
# Out: nhood_correlation_<A>_x_<B>.tsv (per nhood: best match, r), summary.tsv,
#      nhood_best_match_hist.pdf
source("wf_common.R")
suppressPackageStartupMessages({ library(miloR); library(SingleCellExperiment) })
a <- commandArgs(trailingOnly = TRUE); if (length(a) < 2) stop("usage: compare_nhoods.R <cross_integrated.rds> <out_dir> [options]")
opt <- function(k, d) { i <- which(a == paste0("--", k)); if (length(i)) a[i + 1] else d }
od <- a[2]; dir.create(od, showWarnings = FALSE, recursive = TRUE)
k <- as.integer(opt("k", 40)); d <- as.integer(opt("d", 40)); prop <- as.numeric(opt("prop", 0.3)); n_hvg <- as.integer(opt("hvg", 8000)); col <- opt("col", "species")
obj <- JoinLayers(readRDS(a[1])); stopifnot(col %in% colnames(obj@meta.data))
obj <- FindVariableFeatures(obj, nfeatures = n_hvg, verbose = FALSE); hv <- VariableFeatures(obj)
sce <- as.SingleCellExperiment(obj); milo <- Milo(sce)
milo <- buildGraph(milo, k = k, d = min(d, ncol(reducedDim(milo, "HARMONY"))), reduced.dim = "HARMONY")
set.seed(SEED); milo <- makeNhoods(milo, prop = prop, k = k, d = min(d, ncol(reducedDim(milo, "HARMONY"))), refined = TRUE, reduced_dims = "HARMONY")
nh <- nhoods(milo); msg(ncol(nh), "neighbourhoods")
X <- LayerData(obj, layer = "data")[hv, ]
sp <- obj@meta.data[[col]]; levels_sp <- sort(unique(sp))
# per-neighbourhood mean profile per species (only cells of that species in the nhood)
prof <- lapply(levels_sp, function(s) { m <- nh[sp == s, , drop = FALSE]; n <- Matrix::colSums(m)
  p <- as.matrix(X[, sp == s] %*% m); p <- sweep(p, 2, pmax(n, 1), "/"); p[, n >= 10, drop = FALSE] })
names(prof) <- levels_sp
rows <- list()
for (i in seq_along(levels_sp)) for (j in seq_along(levels_sp)) if (i < j) {
  A <- prof[[i]]; B <- prof[[j]]; if (!ncol(A) || !ncol(B)) next
  r <- cor(A, B, method = "spearman")
  best <- data.frame(nhood_A = colnames(A), best_nhood_B = colnames(B)[apply(r, 1, which.max)], r_best = round(apply(r, 1, max), 3),
                     same_nhood_r = round(ifelse(colnames(A) %in% colnames(B), r[cbind(seq_len(nrow(r)), match(colnames(A), colnames(B)))], NA), 3))
  write_tsv(best, file.path(od, paste0("nhood_correlation_", levels_sp[i], "_x_", levels_sp[j], ".tsv")))
  rows[[paste(i, j)]] <- data.frame(A = levels_sp[i], B = levels_sp[j], nhoods_A = ncol(A), nhoods_B = ncol(B), median_r_best = median(best$r_best),
                                    median_r_same = median(best$same_nhood_r, na.rm = TRUE), frac_r_best_over_0.5 = round(mean(best$r_best > 0.5), 3))
  safe_plot(save_plot(ggplot(best, aes(r_best)) + geom_histogram(bins = 40) + theme_bw() + ggtitle(paste("Best-match neighbourhood correlation", levels_sp[i], "vs", levels_sp[j])),
                      file.path(od, paste0("nhood_best_match_hist_", levels_sp[i], "_x_", levels_sp[j], ".pdf")), w = 7, h = 5))
}
s <- bind_rows(rows); write_tsv(s, file.path(od, "summary.tsv")); print(s)
msg("wrote", od)
