# 14_enrichment.R — GO enrichment for a NON-MODEL species, using the
# eggNOG-mapper annotations (13) as a custom TERM2GENE universe.
# Runs automatically from run_R_steps.sbatch when EGGNOG_ANNOTATIONS is set.
# In:  EGGNOG_ANNOTATIONS, ${DATA}/07_dds.rds (DE lists), ${OUT}/09_wgcna/
#      gene_modules.tsv (module lists)
# Out: ${DATA}/14_enrichment.rds, tables/plots in ${OUT}/14_enrichment/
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

# ---- parse emapper annotations: protein -> GO terms -------------------------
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

run_enrich <- function(genes, universe, label) {
  if (length(genes) < 10) { msg("skip", label, "- <10 genes"); return(NULL) }
  e <- enricher(genes, TERM2GENE = t2g, universe = universe,
                pvalueCutoff = 0.05, qvalueCutoff = 0.2)
  if (is.null(e) || nrow(as.data.frame(e)) == 0) {
    msg(label, "- no enriched terms"); return(NULL)
  }
  write.table(as.data.frame(e),
              file.path(od, paste0("enrich_", label, ".tsv")),
              sep = "\t", quote = FALSE, row.names = FALSE)
  save_plot(dotplot(e, showCategory = 20) + ggtitle(label),
            file.path(od, paste0("enrich_", label, ".pdf")), w = 9, h = 8)
  msg(label, ":", nrow(as.data.frame(e)), "enriched GO terms")
  e
}

results <- list()

# ---- DE gene lists from 07 ----------------------------------------------
pb <- readRDS(file.path(DATA, "07_dds.rds"))
for (ct in names(pb$per_celltype)) {
  r <- pb$per_celltype[[ct]]
  sig <- rownames(r)[!is.na(r$padj) & r$padj < 0.05]
  results[[paste0("DE_", ct)]] <-
    run_enrich(sig, rownames(r), paste0("DE_", gsub("[^A-Za-z0-9]", "_", ct)))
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

saveRDS(results, file.path(DATA, "14_enrichment.rds"))
msg("wrote", file.path(DATA, "14_enrichment.rds"))
