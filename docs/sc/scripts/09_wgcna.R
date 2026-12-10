# 09_wgcna.R — co-expression modules. Two modes (WGCNA_MODE):
#   samples (default): on sample-level pseudobulk (vst from 07), module eigengenes
#                      vs condition. Workshop Module 14. Needs many samples.
#   cells:             single-cell WGCNA as in Healey et al. 2024/2026: bicor
#                      network on up to WGCNA_MAX_CELLS cells x WGCNA_N_GENES
#                      variable genes (per WGCNA_BY level, e.g. species, when
#                      set), soft threshold WGCNA_POWER or the lowest reaching
#                      R^2 >= 0.8 in 2..10, cutreeDynamic (deepSplit
#                      WGCNA_DEEP_SPLIT, minClusterSize WGCNA_MIN_MODULE), merge at
#                      WGCNA_MERGE_CUT; then module-cluster association as a
#                      t-statistic of module eigengene scores (cells in the
#                      cluster vs the rest) with WGCNA_PERMUTATIONS label
#                      permutations and FDR; and kME (connectivity) per gene.
#
# In plain words:
#   Finds groups of genes whose expression rises and falls together (modules)
#   and asks which conditions (samples mode) or which cell types (cells mode)
#   each module belongs to. In cells mode the module–cluster table is the
#   backbone of the papers' gene-regulatory-network figures, and the hub genes
#   (highest kME) are the candidates for the Cytoscape network (09c).
#
# In:  ${DATA}/07_dds.rds (samples) or ${DATA}/06_annotated.rds (cells)
# Out: ${DATA}/09_wgcna.rds, ${OUT}/09_wgcna/ (gene_modules.tsv, module_trait.tsv or
#      module_cluster.tsv, kME.tsv, hub_genes.tsv, soft_threshold.pdf, heatmaps;
#      cytoscape_edges.tsv + cytoscape_nodes.tsv for the top edges per module)

source("wf_common.R")
suppressPackageStartupMessages(library(WGCNA))
od <- outdir("09_wgcna")
options(stringsAsFactors = FALSE); allowWGCNAThreads()
mode <- tolower(ev("WGCNA_MODE", "samples"))
n_genes <- evn("WGCNA_N_GENES", if (mode == "cells") 3000 else 5000)
power_cfg <- ev("WGCNA_POWER")
min_mod <- evn("WGCNA_MIN_MODULE", if (mode == "cells") 15 else 30)
deep <- evn("WGCNA_DEEP_SPLIT", 2); merge_cut <- evn("WGCNA_MERGE_CUT", if (mode == "cells") 0.3 else 0.25)
max_cells <- evn("WGCNA_MAX_CELLS", 20000); by <- ev("WGCNA_BY"); n_perm <- evn("WGCNA_PERMUTATIONS", 1000)
edges_per_module <- 200

pick_power <- function(datExpr, cor_fun, tag) {
  powers <- if (mode == "cells") 1:10 else c(1:10, seq(12, 20, 2))
  sft <- pickSoftThreshold(datExpr, powerVector = powers, networkType = "signed", corFnc = cor_fun, verbose = 0)
  pdf(file.path(od, paste0("soft_threshold", tag, ".pdf")), width = 9, height = 5); par(mfrow = c(1, 2))
  plot(sft$fitIndices$Power, -sign(sft$fitIndices$slope) * sft$fitIndices$SFT.R.sq, type = "b", xlab = "Soft threshold (power)", ylab = "Signed R^2"); abline(h = 0.8, col = "red")
  plot(sft$fitIndices$Power, sft$fitIndices$mean.k., type = "b", xlab = "Soft threshold (power)", ylab = "Mean connectivity"); dev.off()
  p <- if (nzchar(power_cfg)) as.numeric(power_cfg) else sft$powerEstimate
  if (is.na(p)) { p <- if (mode == "cells") 5 else 12; msg("no power reached R^2=0.8; using fallback", p) }
  msg("soft-threshold power", tag, ":", p); p
}

build_modules <- function(datExpr, power, cor_fun, tag = "") {
  # explicit (not blockwise) construction so cutreeDynamic settings are exact
  adj <- adjacency(datExpr, power = power, type = "signed", corFnc = cor_fun)
  tom <- TOMsimilarity(adj, TOMType = "signed", verbose = 0); diss <- 1 - tom
  tree <- hclust(as.dist(diss), method = "average")
  lab <- cutreeDynamic(dendro = tree, distM = diss, deepSplit = deep, pamRespectsDendro = FALSE, minClusterSize = min_mod, verbose = 0)
  me <- moduleEigengenes(datExpr, colors = lab)$eigengenes
  mg <- mergeCloseModules(datExpr, lab, cutHeight = merge_cut, verbose = 0)
  colors <- mg$colors; MEs <- orderMEs(mg$newMEs)
  # relabel modules M1..Mk by size, M0 = unassigned
  sz <- sort(table(colors[colors != 0]), decreasing = TRUE); map <- setNames(seq_along(sz), names(sz)); map["0"] <- 0
  colors <- unname(map[as.character(colors)]); colnames(MEs) <- paste0("ME", map[sub("^ME", "", colnames(MEs))])
  kme <- signedKME(datExpr, MEs, corFnc = cor_fun); colnames(kme) <- sub("^kME", "kME_M", colnames(kme))
  list(colors = colors, MEs = MEs, kME = kme, tree = tree, adj = adj)
}

write_cytoscape <- function(adj, colors, genes, kme, tag = "") {
  rows <- list(); nodes <- list()
  for (m in setdiff(unique(colors), 0)) {
    g <- genes[colors == m]; if (length(g) < 3) next
    sub <- adj[g, g]; sub[lower.tri(sub, diag = TRUE)] <- NA
    e <- which(!is.na(sub), arr.ind = TRUE); df <- data.frame(from = g[e[, 1]], to = g[e[, 2]], weight = sub[e], module = paste0("M", m))
    df <- df[order(df$weight, decreasing = TRUE), ]; rows[[m]] <- head(df, edges_per_module)
    k <- kme[g, paste0("kME_M", m)]; nodes[[m]] <- data.frame(gene = g, module = paste0("M", m), kME = round(k, 3), hub = k >= quantile(k, 0.9))
  }
  if (length(rows)) { write_tsv(bind_rows(rows), file.path(od, paste0("cytoscape_edges", tag, ".tsv"))); write_tsv(bind_rows(nodes), file.path(od, paste0("cytoscape_nodes", tag, ".tsv"))) }
}

results <- list()
if (mode == "samples") {
  pb <- readRDS(file.path(DATA, "07_dds.rds")); vst <- pb$vst_all; coldata <- pb$coldata
  sel <- order(apply(vst, 1, var), decreasing = TRUE)[seq_len(min(n_genes, nrow(vst)))]
  datExpr <- t(vst[sel, ]); gsg <- goodSamplesGenes(datExpr, verbose = 0); datExpr <- datExpr[gsg$goodSamples, gsg$goodGenes]
  msg(nrow(datExpr), "samples x", ncol(datExpr), "genes into WGCNA (samples mode)")
  power <- pick_power(datExpr, "cor", "")
  net <- blockwiseModules(datExpr, power = power, networkType = "signed", TOMType = "signed", minModuleSize = min_mod,
                          mergeCutHeight = merge_cut, numericLabels = TRUE, maxBlockSize = 6000, verbose = 0)
  mods <- data.frame(gene = colnames(datExpr), module = paste0("M", net$colors))
  write_tsv(mods, file.path(od, "gene_modules.tsv")); msg(length(unique(net$colors)) - 1, "modules (plus unassigned M0)")
  MEs <- orderMEs(net$MEs)
  f <- ev("DE_FACTOR", "condition"); trait <- as.numeric(factor(coldata[rownames(datExpr), f])) - 1
  cor_mt <- cor(MEs, trait, use = "p"); p_mt <- corPvalueStudent(cor_mt, nrow(datExpr))
  mt <- data.frame(module = rownames(cor_mt), cor_condition = cor_mt[, 1], p = p_mt[, 1])
  write_tsv(mt[order(mt$p), ], file.path(od, "module_trait.tsv"))
  pdf(file.path(od, "module_trait_heatmap.pdf"), width = 5, height = max(4, 0.3 * nrow(cor_mt)))
  labeledHeatmap(Matrix = cor_mt, xLabels = f, yLabels = rownames(cor_mt), colorLabels = FALSE, colors = blueWhiteRed(50),
                 textMatrix = paste0(signif(cor_mt, 2), "\n(", signif(p_mt, 1), ")"), setStdMargins = FALSE, main = paste("Module -", f, "correlation")); dev.off()
  kme <- signedKME(datExpr, MEs); colnames(kme) <- sub("^kME", "kME_M", colnames(kme))
  write_tsv(cbind(gene = rownames(kme), round(kme, 3)), file.path(od, "kME.tsv"))
  adj <- adjacency(datExpr, power = power, type = "signed")
  safe_plot(write_cytoscape(adj, net$colors, colnames(datExpr), kme))
  results <- list(mode = mode, net = net, power = power, datExpr_genes = colnames(datExpr), module_trait = mt, kME = kme)
} else if (mode == "cells") {
  obj <- readRDS(file.path(DATA, "06_annotated.rds")); obj <- JoinLayers(obj)
  groups <- if (nzchar(by) && by %in% colnames(obj@meta.data)) split(colnames(obj), obj@meta.data[[by]]) else list(all = colnames(obj))
  all_mods <- list(); all_mc <- list(); per_group <- list()
  for (gname in names(groups)) {
    tag <- if (length(groups) > 1) paste0("_", gname) else ""
    cells <- groups[[gname]]; set.seed(SEED); if (length(cells) > max_cells) cells <- sample(cells, max_cells)
    sub <- subset(obj, cells = cells)
    sub <- FindVariableFeatures(sub, nfeatures = n_genes, verbose = FALSE)
    datExpr <- t(as.matrix(LayerData(sub, layer = "data")[VariableFeatures(sub), ]))
    gsg <- goodSamplesGenes(datExpr, verbose = 0); datExpr <- datExpr[gsg$goodSamples, gsg$goodGenes]
    msg(gname, ":", nrow(datExpr), "cells x", ncol(datExpr), "genes (bicor, signed)")
    power <- pick_power(datExpr, "bicor", tag)
    bm <- build_modules(datExpr, power, "bicor", tag)
    genes <- colnames(datExpr); mods <- data.frame(group = gname, gene = genes, module = paste0("M", bm$colors))
    all_mods[[gname]] <- mods; msg(gname, ":", length(setdiff(unique(bm$colors), 0)), "modules")
    write_tsv(cbind(gene = rownames(bm$kME), round(bm$kME, 3)), file.path(od, paste0("kME", tag, ".tsv")))
    hubs <- bind_rows(lapply(setdiff(unique(bm$colors), 0), function(m) { g <- genes[bm$colors == m]; k <- bm$kME[g, paste0("kME_M", m)]
      data.frame(group = gname, module = paste0("M", m), gene = g[order(k, decreasing = TRUE)][1:min(10, length(g))], kME = round(sort(k, decreasing = TRUE)[1:min(10, length(g))], 3)) }))
    write_tsv(hubs, file.path(od, paste0("hub_genes", tag, ".tsv")))
    # module-cluster association: t-statistic of ME scores, cells in cluster vs rest, permutation p + FDR
    cl <- as.character(sub$celltype[match(rownames(datExpr), colnames(sub))]); ME <- as.matrix(bm$MEs)
    tstat <- function(labels) sapply(unique(cl), function(c) { i <- labels == c; apply(ME, 2, function(x) if (sum(i) > 2 && sum(!i) > 2) t.test(x[i], x[!i])$statistic else NA) })
    obs <- tstat(cl); set.seed(SEED)
    perm_max <- replicate(n_perm, { p <- sample(cl); max(abs(tstat(p)), na.rm = TRUE) })
    pv <- matrix(sapply(abs(obs), function(t) mean(perm_max >= t)), nrow = nrow(obs), dimnames = dimnames(obs))
    mc <- as.data.frame(as.table(obs)); names(mc) <- c("module", "celltype", "t"); mc$module <- sub("^ME", "", mc$module)
    mc$p_perm <- as.vector(pv); mc$fdr <- p.adjust(mc$p_perm, "BH"); mc$group <- gname
    mc <- mc[order(mc$fdr, -abs(mc$t)), ]; all_mc[[gname]] <- mc
    write_tsv(mc, file.path(od, paste0("module_cluster", tag, ".tsv")))
    safe_plot({ pdf(file.path(od, paste0("module_cluster_heatmap", tag, ".pdf")), width = max(6, 0.4 * ncol(obs)), height = max(4, 0.3 * nrow(obs)))
      labeledHeatmap(Matrix = obs, xLabels = colnames(obs), yLabels = rownames(obs), colors = blueWhiteRed(50), colorLabels = FALSE,
                     textMatrix = ifelse(pv < 0.05, "*", ""), setStdMargins = FALSE, main = paste("Module eigengene t-statistic by cell type", gname)); dev.off() })
    safe_plot(write_cytoscape(bm$adj, bm$colors, genes, bm$kME, tag))
    per_group[[gname]] <- list(colors = bm$colors, genes = genes, MEs = bm$MEs, kME = bm$kME, power = power, cells = rownames(datExpr))
  }
  mods <- bind_rows(all_mods); if (length(groups) == 1) mods$group <- NULL
  write_tsv(mods, file.path(od, "gene_modules.tsv"))
  mc <- bind_rows(all_mc); write_tsv(mc, file.path(od, "module_cluster.tsv"))
  msg(sum(mc$fdr < 0.05), "module-cluster pairs at FDR<0.05 (", n_perm, "permutations )")
  results <- list(mode = mode, by = by, groups = per_group, module_cluster = mc)
} else stop("WGCNA_MODE must be samples or cells")

saveRDS(results, file.path(DATA, "09_wgcna.rds"))
msg("wrote", file.path(DATA, "09_wgcna.rds"))
