# 09c_wgcna_connectivity.R - which genes hold a module together? Connectivity
# drop-out: remove each hub gene in turn and measure how much the module's
# intramodular connectivity falls (Healey et al. 2026). Runs after 09 in cells
# mode when WGCNA_CONNECTIVITY=1.
#
# In plain words:
#   A module is a set of co-expressed genes; some genes are its hubs. Dropping
#   a hub and re-measuring how connected the rest are ranks genes by how much
#   the module depends on them, which is the paper's way of nominating
#   candidate regulators. Also compares hub rank between WGCNA_BY groups
#   (species) for modules present in more than one.
#
# In:  ${DATA}/09_wgcna.rds (cells mode), ${DATA}/06_annotated.rds
# Out: ${DATA}/09c_connectivity.rds, ${OUT}/09c_connectivity/ (dropout_<group>.tsv,
#      hub_rank_by_group.tsv)

source("wf_common.R")
suppressPackageStartupMessages(library(WGCNA))
od <- outdir("09c_connectivity")
w <- readRDS(file.path(DATA, "09_wgcna.rds"))
if (!identical(w$mode, "cells")) { msg("09c needs WGCNA_MODE=cells; nothing to do"); saveRDS(NULL, file.path(DATA, "09c_connectivity.rds")); quit(save = "no") }
obj <- JoinLayers(readRDS(file.path(DATA, "06_annotated.rds")))
top_n <- evn("WGCNA_DROPOUT_N", 20); max_genes <- evn("WGCNA_DROPOUT_MAX_GENES", 500)
all <- list()
for (g in names(w$groups)) {
  G <- w$groups[[g]]; X <- t(as.matrix(LayerData(obj, layer = "data")[G$genes, G$cells]))
  rows <- list()
  for (m in setdiff(unique(G$colors), 0)) {
    genes <- G$genes[G$colors == m]; if (length(genes) < 10) next
    k <- G$kME[genes, paste0("kME_M", m)]
    if (length(genes) > max_genes) { keep <- order(k, decreasing = TRUE)[1:max_genes]; genes <- genes[keep]; k <- k[keep]; msg("module M", m, ": top", max_genes, "genes by kME used for the drop-out") }
    hubs <- genes[order(k, decreasing = TRUE)][1:min(top_n, length(genes))]
    adj <- adjacency(X[, genes], power = G$power, type = "signed", corFnc = "bicor")
    base <- mean(rowSums(adj) - 1)
    for (h in hubs) { a2 <- adj[genes != h, genes != h]; rows[[paste(m, h)]] <- data.frame(group = g, module = paste0("M", m), gene = h, kME = round(k[genes == h], 3),
      mean_connectivity_without = round(mean(rowSums(a2) - 1), 4), drop_pct = round(100 * (base - mean(rowSums(a2) - 1)) / base, 2)) }
  }
  d <- bind_rows(rows) |> arrange(module, desc(drop_pct)); write_tsv(d, file.path(od, paste0("dropout_", g, ".tsv"))); all[[g]] <- d
  msg(g, ":", nrow(d), "hub drop-outs over", length(unique(d$module)), "modules")
}
res <- bind_rows(all)
if (length(all) > 1) safe_plot({
  # hub rank agreement between groups for genes shared across modules (by gene)
  r <- res |> group_by(group, gene) |> summarise(best_drop = max(drop_pct), .groups = "drop") |>
    tidyr::pivot_wider(names_from = group, values_from = best_drop)
  write_tsv(r, file.path(od, "hub_rank_by_group.tsv"))
})
saveRDS(res, file.path(DATA, "09c_connectivity.rds")); msg("wrote", file.path(DATA, "09c_connectivity.rds"))
