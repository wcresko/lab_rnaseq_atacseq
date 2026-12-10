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
#      gene_modules.tsv (module lists), ${OUT}/06_markers/markers_all.tsv (ENRICH_MARKERS=1)
# Out: ${DATA}/14_enrichment.rds, tables/plots in ${OUT}/14_enrichment/
# With --bulk (run_bulk_steps.sbatch): reads ${BULK_DATA}/B04_dds.rds instead and
#      writes ${BULK_OUT}/B05_enrichment/ + ${BULK_DATA}/B05_enrichment.rds.
#
# Gene-set sources (all optional beyond GO from emapper):
#   KEGG=1        KEGG pathways. KEGG_ORG is a KEGG organism code with gene ids
#                 matching yours (rare for a non-model species); otherwise the
#                 ORTHOLOG_TABLE maps your genes to a model species (zebrafish
#                 "dre" by default) and the pathways are fetched for that species
#                 through KEGGREST (needs network at run time; cached in ${OUT}).
#                 This is the keggConv route used in Healey et al. 2024.
#   GENE_SETS_GMT a .gmt file of your own sets (one set per line: name, description,
#                 genes), e.g. from MSigDB after ortholog renaming, or lab-curated.
#
# Two tests:
#   ORA  (clusterProfiler::enricher): are GO terms over-represented among the
#        significant genes (padj < DE_ALPHA) vs all tested genes? Needs a cutoff.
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
BULK <- "--bulk" %in% commandArgs(trailingOnly = TRUE)
if (BULK) {
  BULK_DATA <- ev("BULK_DATA", file.path(WORK, "analysis", "bulk", "data"))
  od <- file.path(ev("BULK_OUT", file.path(WORK, "analysis", "bulk", "output")), "B05_enrichment")
  dir.create(od, recursive = TRUE, showWarnings = FALSE); dir.create(BULK_DATA, recursive = TRUE, showWarnings = FALSE)
} else od <- outdir("14_enrichment")
go_source <- tolower(ev("GO_SOURCE", "eggnog"))   # eggnog (13) | ensembl (biomaRt, for species Ensembl annotates)
ann_file <- ev("EGGNOG_ANNOTATIONS")
if (go_source == "eggnog") stopifnot(nzchar(ann_file), file.exists(ann_file))
do_gsea <- evn("GSEA", 1) == 1 && has_pkg("fgsea")
kegg_method <- tolower(ev("KEGG_METHOD", "ora"))    # ora | gsea | gage (what runs on the KEGG sets)

if (go_source == "ensembl") {
  # ---- GO from Ensembl through biomaRt (GO_ENSEMBL_DATASET, e.g. gaculeatus_gene_ensembl), cached ----
  # Ensembl's GO for stickleback is what Small et al. 2017 used (GOstats). Gene ids must be
  # Ensembl gene ids, as in an Ensembl GTF; the table is cached under LAB_SHARED/annotations.
  if (!has_pkg("biomaRt")) stop("GO_SOURCE=ensembl needs the biomaRt package")
  dataset <- ev("GO_ENSEMBL_DATASET"); if (!nzchar(dataset)) stop("GO_SOURCE=ensembl needs GO_ENSEMBL_DATASET (e.g. gaculeatus_gene_ensembl)")
  cache_dir <- file.path(ev("LAB_SHARED", od), "annotations"); if (!dir.exists(cache_dir)) cache_dir <- od
  cache <- file.path(cache_dir, paste0("go_", dataset, ".tsv"))
  if (file.exists(cache)) { t2g <- read.delim(cache, stringsAsFactors = FALSE); msg("GO from cache", cache) } else {
    mart <- biomaRt::useEnsembl("genes", dataset = dataset, mirror = ev("ENSEMBL_MIRROR", "www"))
    bm <- biomaRt::getBM(attributes = c("ensembl_gene_id", "go_id"), mart = mart)
    t2g <- dplyr::distinct(data.frame(term = bm$go_id, gene = bm$ensembl_gene_id)); t2g <- t2g[nzchar(t2g$term), ]
    dir.create(cache_dir, showWarnings = FALSE, recursive = TRUE); write_tsv(t2g, cache); msg("GO from Ensembl", dataset, "cached at", cache)
  }
  ann <- NULL
} else {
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
}
msg(nrow(t2g), "GO-gene pairs;", length(unique(t2g$gene)), "genes annotated (", go_source, ")")
# The universe of every test below is the set of genes the DE step actually tested
# (after its expression filter), never the whole genome: that is what ORA needs.
# GO term names, when the GO.db package is available (makes tables readable)
t2n <- NULL
if (suppressWarnings(requireNamespace("GO.db", quietly = TRUE))) {
  ids <- unique(t2g$term)
  nm <- suppressMessages(AnnotationDbi::mapIds(GO.db::GO.db, keys = ids, column = "TERM", keytype = "GOID"))
  t2n <- data.frame(term = ids, name = unname(nm))
}

# ---- extra collections: KEGG (via orthologs) and a .gmt of your own -----------
collections <- list(GO = list(t2g = t2g, t2n = t2n))
if (evn("KEGG", 0) == 1) safe_plot({
  kegg_org <- ev("KEGG_ORG"); ortho <- NULL
  if (!nzchar(kegg_org)) {
    ortho <- read_orthologs()
    if (is.null(ortho)) stop("KEGG=1 needs KEGG_ORG or an ORTHOLOG_TABLE")
    kegg_org <- ev("KEGG_VIA", "dre")   # model species whose KEGG pathways we borrow
    msg("KEGG via", kegg_org, "orthologs from ORTHOLOG_TABLE")
  }
  cache <- file.path(od, paste0("kegg_", kegg_org, "_pathways.rds"))
  if (file.exists(cache)) kp <- readRDS(cache) else {
    suppressPackageStartupMessages(library(KEGGREST))
    links <- keggLink("pathway", kegg_org); nm <- keggList("pathway", kegg_org)
    conv <- tryCatch(keggConv("ncbi-geneid", kegg_org), error = function(e) NULL)
    kp <- data.frame(term = sub(".*:", "", links), kegg_gene = names(links))
    kp$entrez <- if (!is.null(conv)) sub("ncbi-geneid:", "", conv[kp$kegg_gene]) else NA
    kp$symbol <- tryCatch({ sym <- keggList(kegg_org); sub(";.*", "", sub(".*, ", "", sym[kp$kegg_gene])) }, error = function(e) NA)
    kp$name <- sub(" - .*", "", nm[paste0("path:", kp$term)])
    saveRDS(kp, cache)
  }
  if (is.null(ortho)) {
    kt2g <- data.frame(term = kp$term, gene = kp$symbol)
  } else {
    # ortholog table: column 1 = our gene, a column named like the model species or 2nd column
    oc <- grep(kegg_org, names(ortho), ignore.case = TRUE, value = TRUE); oc <- if (length(oc)) oc[1] else names(ortho)[2]
    o <- ortho[, c(1, which(names(ortho) == oc))]; names(o) <- c("gene", "model")
    hit <- match(kp$symbol, o$model); hit2 <- match(kp$entrez, o$model); hit[is.na(hit)] <- hit2[is.na(hit)]
    kt2g <- data.frame(term = kp$term, gene = o$gene[hit])
  }
  kt2g <- dplyr::distinct(kt2g[!is.na(kt2g$gene) & nzchar(kt2g$gene), ])
  msg("KEGG:", length(unique(kt2g$term)), "pathways,", length(unique(kt2g$gene)), "of our genes mapped")
  collections$KEGG <- list(t2g = kt2g, t2n = dplyr::distinct(kp[, c("term", "name")]))
  # our gene -> model-species Entrez id, for Pathview maps (PATHVIEW=1)
  kegg_org_used <<- kegg_org
  kegg_entrez <<- if (is.null(ortho)) NULL else { m <- data.frame(gene = o$gene[hit], entrez = kp$entrez); dplyr::distinct(m[!is.na(m$gene) & !is.na(m$entrez), ]) }
})
if (!exists("kegg_org_used")) { kegg_org_used <- NULL; kegg_entrez <- NULL }

# ---- KEGG_METHOD=gage: GAGE on the KEGG sets with the ranked statistic (Luo 2009), the
# route of Small et al. 2017; with PATHVIEW=1 the top pathways are drawn with our fold
# changes on the model species' map (needs network; files under <od>/pathview/)
run_gage <- function(stat, lfc, label) {
  if (!"KEGG" %in% names(collections) || !has_pkg("gage")) return(NULL)
  sets <- split(collections$KEGG$t2g$gene, collections$KEGG$t2g$term)
  stat <- stat[!is.na(stat)]; stat <- stat[!duplicated(names(stat))]
  g <- gage::gage(matrix(stat, ncol = 1, dimnames = list(names(stat), "stat")), gsets = sets, ref = NULL, samp = NULL, same.dir = TRUE, set.size = c(10, 500))
  up <- as.data.frame(g$greater); dn <- as.data.frame(g$less)
  res <- rbind(cbind(direction = "up", term = rownames(up), up), cbind(direction = "down", term = rownames(dn), dn))
  res <- res[!is.na(res$q.val), ]; res$name <- collections$KEGG$t2n$name[match(res$term, collections$KEGG$t2n$term)]
  res <- res[order(res$q.val), ]
  write_tsv(res, file.path(od, paste0("gage_KEGG_", label, ".tsv")))
  msg("GAGE KEGG", label, ":", sum(res$q.val < ALPHA), "pathways at q <", ALPHA)
  if (evn("PATHVIEW", 0) == 1 && has_pkg("pathview") && !is.null(kegg_entrez) && !is.null(kegg_org_used)) safe_plot({
    top <- head(res$term[res$q.val < ALPHA], evn("PATHVIEW_N", 5)); if (!length(top)) return(NULL)
    gd <- lfc[kegg_entrez$gene]; names(gd) <- kegg_entrez$entrez; gd <- gd[!is.na(gd)]
    pv_dir <- file.path(od, "pathview"); dir.create(pv_dir, showWarnings = FALSE); old <- setwd(pv_dir); on.exit(setwd(old))
    for (pid in top) tryCatch(pathview::pathview(gene.data = gd, pathway.id = sub(paste0("^", kegg_org_used), "", pid), species = kegg_org_used,
                                                 out.suffix = label, kegg.native = TRUE, limit = list(gene = 2)),
                              error = function(e) msg("pathview", pid, "failed:", conditionMessage(e)))
    msg("Pathview maps for", length(top), "pathways in", pv_dir)
  })
  res
}

gmt <- ev("GENE_SETS_GMT")
if (nzchar(gmt) && file.exists(gmt)) safe_plot({
  g <- clusterProfiler::read.gmt(gmt); names(g) <- c("term", "gene")
  collections$GMT <- list(t2g = g, t2n = NULL)
  msg("GMT:", length(unique(g$term)), "sets from", basename(gmt))
})

run_enrich <- function(genes, universe, label, coll = "GO") {
  if (coll != "GO") label <- paste0(coll, "_", label)
  cc <- collections[[coll]]
  if (length(genes) < 10) { msg("skip", label, "- <10 genes"); return(NULL) }
  e <- enricher(genes, TERM2GENE = cc$t2g, TERM2NAME = cc$t2n, universe = universe,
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

run_gsea <- function(stat, label, coll = "GO") {
  if (coll != "GO") label <- paste0(coll, "_", label)
  cc <- collections[[coll]]; t2n <- cc$t2n; sets <- split(cc$t2g$gene, cc$t2g$term)
  stat <- stat[!is.na(stat)]; stat <- stat[!duplicated(names(stat))]
  if (length(stat) < 100) { msg("skip GSEA", label, "- <100 ranked genes"); return(NULL) }
  set.seed(SEED)
  g <- fgsea::fgsea(pathways = sets, stats = sort(stat), minSize = 10, maxSize = 500)
  g <- g[order(g$padj), ]
  if (!is.null(t2n)) g$name <- t2n$name[match(g$pathway, t2n$term)]
  g$leadingEdge <- vapply(g$leadingEdge, paste, character(1), collapse = ",")
  write_tsv(as.data.frame(g), file.path(od, paste0("gsea_", label, ".tsv")))
  msg("GSEA", label, ":", sum(g$padj < ALPHA, na.rm = TRUE), "terms at padj <", ALPHA)
  safe_plot({
    top <- head(g[g$padj < ALPHA, ], 20)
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
enrich_all <- function(genes, universe, label) for (coll in names(collections))
  results[[paste(coll, label, sep = "|")]] <<- run_enrich(genes, universe, label, coll)
gsea_all <- function(stat, label) if (do_gsea) for (coll in names(collections))
  results[[paste("GSEA", coll, label, sep = "|")]] <<- run_gsea(stat, label, coll)
gage_all <- function(stat, lfc, label) if (kegg_method == "gage") results[[paste("GAGE", "KEGG", label, sep = "|")]] <<- run_gage(stat, lfc, label)

if (BULK) {
  # ---- bulk RNA-seq DE lists from B04 (one entry per contrast) ----------------------
  b <- readRDS(file.path(BULK_DATA, "B04_dds.rds"))
  for (key in names(b$results)) {
    r <- b$results[[key]]; label <- paste0("DE_", gsub("[^A-Za-z0-9]", "_", key))
    enrich_all(rownames(r)[!is.na(r$padj) & r$padj < ALPHA], rownames(r), label)
    gsea_all(setNames(r$stat, rownames(r)), label)
    gage_all(setNames(r$stat, rownames(r)), setNames(r$log2FoldChange, rownames(r)), label)
  }
  saveRDS(results, file.path(BULK_DATA, "B05_enrichment.rds"))
  msg("wrote", file.path(BULK_DATA, "B05_enrichment.rds")); quit(save = "no")
}

# ---- DE gene lists from 07 (one entry per cell type | contrast) ----------------
pb <- readRDS(file.path(DATA, "07_dds.rds"))
for (key in names(pb$per_celltype)) {
  r <- pb$per_celltype[[key]]
  label <- paste0("DE_", gsub("[^A-Za-z0-9]", "_", key))
  enrich_all(rownames(r)[!is.na(r$padj) & r$padj < ALPHA], rownames(r), label)
  gsea_all(setNames(r$stat, rownames(r)), label)
  gage_all(setNames(r$stat, rownames(r)), setNames(r$log2FoldChange, rownames(r)), label)
}

# ---- cluster / cell-type markers from 06 (ENRICH_MARKERS=1): what is each cluster? ----
mk_file <- file.path(OUT, "06_markers", "markers_all.tsv")
if (evn("ENRICH_MARKERS", 1) == 1 && file.exists(mk_file)) {
  mk <- read.delim(mk_file, stringsAsFactors = FALSE)
  universe <- unique(mk$gene)
  for (cl in unique(mk$cluster)) {
    g <- mk$gene[mk$cluster == cl & mk$p_val_adj < 0.05]
    enrich_all(g, universe, paste0("markers_", gsub("[^A-Za-z0-9]", "_", cl)))
  }
}

# ---- WGCNA modules from 09 ----------------------------------------------
mod_file <- file.path(OUT, "09_wgcna", "gene_modules.tsv")
if (file.exists(mod_file)) {
  mods <- read.delim(mod_file, stringsAsFactors = FALSE)
  for (m in setdiff(unique(mods$module), "M0")) {
    g <- mods$gene[mods$module == m]
    enrich_all(g, mods$gene, paste0("WGCNA_", m))
  }
}
# ---- hdWGCNA modules from 09b (if run) ----------------------------------
for (mf in list.files(file.path(OUT, "09b_hdwgcna"), pattern = "^modules_.*tsv$", full.names = TRUE)) {
  mods <- read.delim(mf, stringsAsFactors = FALSE); tag <- sub("^modules_(.*)\\.tsv$", "\\1", basename(mf))
  for (m in setdiff(unique(mods$module), "grey")) {
    enrich_all(mods$gene_name[mods$module == m], mods$gene_name, paste0("hdWGCNA_", tag, "_", m))
  }
}

saveRDS(results, file.path(DATA, "14_enrichment.rds"))
msg("wrote", file.path(DATA, "14_enrichment.rds"))
