# 14_enrichment.R — GO enrichment for a NON-MODEL species, using the
# eggNOG-mapper annotations (13) as a custom TERM2GENE universe.
#
# In plain words:
#   Turns gene lists into biology: which functions (GO terms) are
#   over-represented among the genes that changed in each comparison or that
#   make up each module. Uses the labels from step 13 instead of a human
#   database.
#
# Runs automatically from run_R_steps.sbatch when EGGNOG_ANNOTATIONS is set.
# In:  EGGNOG_ANNOTATIONS, ${DATA}/07_dds.rds (DE lists), ${OUT}/09_wgcna/
#      gene_modules.tsv (module lists)
# Out: ${DATA}/14_enrichment.rds, tables/plots in ${OUT}/14_enrichment/
#
# Two tests:
#   ORA  (clusterProfiler::enricher): are GO terms over-represented among the
#        significant genes (padj < 0.05) vs all tested genes? Needs a cutoff.
#   GSEA (fgsea, when GSEA=1): are a term's genes concentrated at the top or
#        bottom of the FULL list ranked by the DESeq2 Wald statistic? No cutoff;
#        catches coordinated small changes. Run per DE contrast.
#
# NOTE on IDs: emapper annotates PROTEIN ids. If your proteome's protein ids
# differ from the GTF's gene ids (common), supply the optional two-column
# mapping file ${WORK}/ref/eggnog/protein2gene.tsv (protein<TAB>gene);
# without it, protein ids are converted by stripping a trailing ".1"-style
# version suffix, which is often enough for NCBI annotations.

source("wf_common.R")
suppressPackageStartupMessages(library(clusterProfiler))
od <- outdir("14_enrichment")
ann_file <- ev("EGGNOG_ANNOTATIONS")
stopifnot(nzchar(ann_file), file.exists(ann_file))
do_gsea <- evn("GSEA", 1) == 1 && has_pkg("fgsea")

# ---- parse emapper annotations: protein -> GO terms (and descriptions) -------
ann <- read.delim(ann_file, comment.char = "#", header = FALSE,
                  stringsAsFactors = FALSE)
# emapper .annotations columns: 1=query, 10=GOs (v2.1.x); detect by content
go_col <- which(apply(head(ann, 500), 2,
                      function(x) any(grepl("^GO:", x))))[1]
stopifnot(!is.na(go_col))
ann <- ann[ann[[go_col]] != "-", c(1, go_col)]
names(ann) <- c("protein", "GOs")

p2g_file <- file.path(dirname(ann_file), "protein2gene.tsv")
if (file.exists(p2g_file)) {
  p2g <- read.delim(p2g_file, header = TRUE, stringsAsFactors = FALSE)
  ann$gene <- p2g[[2]][match(ann$protein, p2g[[1]])]
} else {
  ann$gene <- sub("\\.\\d+$", "", ann$protein)
}
ann <- ann[!is.na(ann$gene), ]

t2g <- ann |>
  tidyr::separate_rows(GOs, sep = ",") |>
  dplyr::distinct(term = GOs, gene)
msg(nrow(t2g), "GO-gene pairs;", length(unique(t2g$gene)), "genes annotated")
# GO term names, when the GO.db package is available (makes tables readable)
t2n <- NULL
if (suppressWarnings(requireNamespace("GO.db", quietly = TRUE))) {
  ids <- unique(t2g$term)
  nm <- suppressMessages(AnnotationDbi::mapIds(GO.db::GO.db, keys = ids, column = "TERM", keytype = "GOID"))
  t2n <- data.frame(term = ids, name = unname(nm))
}

run_enrich <- function(genes, universe, label) {
  if (length(genes) < 10) { msg("skip", label, "- <10 genes"); return(NULL) }
  e <- enricher(genes, TERM2GENE = t2g, TERM2NAME = t2n, universe = universe,
                pvalueCutoff = 0.05, qvalueCutoff = 0.2)
  if (is.null(e) || nrow(as.data.frame(e)) == 0) {
    msg(label, "- no enriched terms"); return(NULL)
  }
  write.table(as.data.frame(e),
              file.path(od, paste0("enrich_", label, ".tsv")),
              sep = "\t", quote = FALSE, row.names = FALSE)
  safe_plot(save_plot(dotplot(e, showCategory = 20) + ggtitle(label),
            file.path(od, paste0("enrich_", label, ".pdf")), w = 9, h = 8))
  msg(label, ":", nrow(as.data.frame(e)), "enriched GO terms")
  e
}

go_sets <- split(t2g$gene, t2g$term)
run_gsea <- function(stat, label) {
  stat <- stat[!is.na(stat)]; stat <- stat[!duplicated(names(stat))]
  if (length(stat) < 100) { msg("skip GSEA", label, "- <100 ranked genes"); return(NULL) }
  set.seed(1)
  g <- fgsea::fgsea(pathways = go_sets, stats = sort(stat), minSize = 10, maxSize = 500)
  g <- g[order(g$padj), ]
  if (!is.null(t2n)) g$name <- t2n$name[match(g$pathway, t2n$term)]
  g$leadingEdge <- vapply(g$leadingEdge, paste, character(1), collapse = ",")
  write_tsv(as.data.frame(g), file.path(od, paste0("gsea_", label, ".tsv")))
  msg("GSEA", label, ":", sum(g$padj < 0.05, na.rm = TRUE), "terms at padj<0.05")
  safe_plot({
    top <- head(g[g$padj < 0.05, ], 20)
    if (nrow(top)) {
      lab <- if (!is.null(t2n)) ifelse(is.na(top$name), top$pathway, top$name) else top$pathway
      save_plot(ggplot(data.frame(term = factor(lab, levels = rev(lab)), NES = top$NES),
                       aes(NES, term, fill = NES > 0)) + geom_col() + theme_bw() +
                  theme(legend.position = "none") + ggtitle(paste("GSEA", label)),
                file.path(od, paste0("gsea_", label, ".pdf")), w = 9, h = 7)
    }
  })
  as.data.frame(g)
}

results <- list()

# ---- DE gene lists from 07 (one entry per cell type | contrast) ----------------
pb <- readRDS(file.path(DATA, "07_dds.rds"))
for (key in names(pb$per_celltype)) {
  r <- pb$per_celltype[[key]]
  label <- gsub("[^A-Za-z0-9]", "_", key)
  sig <- rownames(r)[!is.na(r$padj) & r$padj < 0.05]
  results[[paste0("DE_", key)]] <- run_enrich(sig, rownames(r), paste0("DE_", label))
  if (do_gsea) results[[paste0("GSEA_", key)]] <-
    run_gsea(setNames(r$stat, rownames(r)), paste0("DE_", label))
}

# ---- WGCNA modules from 09 ----------------------------------------------
mod_file <- file.path(OUT, "09_wgcna", "gene_modules.tsv")
if (file.exists(mod_file)) {
  mods <- read.delim(mod_file, stringsAsFactors = FALSE)
  for (m in setdiff(unique(mods$module), "M0")) {
    g <- mods$gene[mods$module == m]
    results[[paste0("WGCNA_", m)]] <-
      run_enrich(g, mods$gene, paste0("WGCNA_", m))
  }
}
# ---- hdWGCNA modules from 09b (if run) ----------------------------------
for (mf in list.files(file.path(OUT, "09b_hdwgcna"), pattern = "^modules_.*tsv$", full.names = TRUE)) {
  mods <- read.delim(mf, stringsAsFactors = FALSE); tag <- sub("^modules_(.*)\\.tsv$", "\\1", basename(mf))
  for (m in setdiff(unique(mods$module), "grey")) {
    results[[paste0("hdWGCNA_", tag, "_", m)]] <-
      run_enrich(mods$gene_name[mods$module == m], mods$gene_name, paste0("hdWGCNA_", tag, "_", m))
  }
}

saveRDS(results, file.path(DATA, "14_enrichment.rds"))
msg("wrote", file.path(DATA, "14_enrichment.rds"))
