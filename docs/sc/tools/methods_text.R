#!/usr/bin/env Rscript
# tools/methods_text.R - draft the methods paragraph of a run from its provenance.
#
# In plain words:
#   A run's provenance/ folder holds the config that was used, the sample
#   sheet, the pipeline version and commit, and sessionInfo. This turns them
#   into a methods-section draft with the real numbers and versions filled in
#   and ‹angle brackets› where only you know the answer (tissue, stage, why a
#   root was chosen). Paste it into the manuscript and edit; it is a draft.
#
# Usage:  Rscript tools/methods_text.R <run_dir> [out.md]      (run_dir = ${WORK})
#         default out: <run_dir>/analysis/output/methods_draft.md
# No packages needed beyond base R.
args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 1 || args[1] %in% c("-h", "--help")) { cat(readLines(sub("--file=", "", grep("--file=", commandArgs(), value = TRUE)))[2:14], sep = "\n"); quit(status = 0) }
run <- normalizePath(args[1]); out <- if (length(args) >= 2) args[2] else file.path(run, "analysis", "output", "methods_draft.md")
prov <- file.path(run, "analysis", "provenance"); od <- file.path(run, "analysis", "output")
stopifnot("no provenance/ folder (run_R_steps has not finished)" = dir.exists(prov))

# ---- config used ----------------------------------------------------------------
cfg_lines <- readLines(file.path(prov, "config_used.sh"), warn = FALSE)
cfg_lines <- grep("^\\s*export\\s+[A-Z0-9_]+=", cfg_lines, value = TRUE)
kv <- sub("^\\s*export\\s+", "", cfg_lines); kv <- sub("\\s+#.*$", "", kv)
cfg <- setNames(gsub("^[\"']|[\"']$", "", sub("^[^=]+=", "", kv)), sub("=.*$", "", kv))
cfg <- cfg[!duplicated(names(cfg), fromLast = TRUE)]              # later exports win (presets)
g <- function(k, d = NA) { v <- cfg[k]; if (is.na(v) || v == "") d else unname(v) }
ph <- function(x) paste0("‹", x, "›")                     # ‹placeholder›

# ---- versions -------------------------------------------------------------------
vfile <- function(f, d = ph("version")) if (file.exists(file.path(prov, f))) trimws(readLines(file.path(prov, f), warn = FALSE)[1]) else d
pipe_ver <- vfile("pipeline_version.txt"); pipe_commit <- substr(vfile("pipeline_git_commit.txt", ph("commit")), 1, 8)
si <- if (file.exists(file.path(prov, "sessionInfo.txt"))) paste(readLines(file.path(prov, "sessionInfo.txt"), warn = FALSE), collapse = " ") else ""
pkgv <- function(p) { m <- regmatches(si, regexpr(paste0("(^|[ \\[])", p, "_[0-9][0-9.\\-]*"), si)); if (length(m)) sub(".*_", "", m) else ph(paste0(p, " version")) }
pv <- if (file.exists(file.path(prov, "package_versions.tsv"))) read.delim(file.path(prov, "package_versions.tsv"), header = FALSE, col.names = c("pkg", "version")) else NULL
pkgv0 <- pkgv; pkgv <- function(p) { if (!is.null(pv) && p %in% pv$pkg) return(pv$version[match(p, pv$pkg)]); pkgv0(p) }
rver <- { m <- regmatches(si, regexpr("R version [0-9.]+", si)); if (length(m)) sub("R version ", "", m) else ph("R version") }
# tool versions from the conda lock (cellranger is a module; recorded by 02 if present)
lock <- if (file.exists(file.path(prov, "environment_r_lock.txt"))) readLines(file.path(prov, "environment_r_lock.txt"), warn = FALSE) else character()
sw <- if (file.exists(file.path(prov, "software_versions.tsv"))) read.delim(file.path(prov, "software_versions.tsv"), stringsAsFactors = FALSE) else NULL   # tools/check_software.sh
toolv <- function(t) {
  if (!is.null(sw)) { i <- match(tolower(t), tolower(sw$tool)); if (!is.na(i) && !sw$version[i] %in% c("not found", "unknown")) return(sw$version[i]) }
  m <- grep(paste0("/", t, "-[0-9]"), lock, value = TRUE); if (length(m)) sub(paste0(".*/", t, "-([0-9][^-]*)-.*"), "\\1", m[1]) else ph(paste0(t, " version")) }
crv <- { f <- list.files(file.path(run, "counts"), pattern = "cellranger_version.txt|_versions.txt", recursive = TRUE, full.names = TRUE); if (length(f)) trimws(readLines(f[1], warn = FALSE)[1]) else if (!is.null(sw) && "cellranger" %in% sw$tool && !sw$version[sw$tool == "cellranger"][1] %in% c("not found", "unknown")) sw$version[sw$tool == "cellranger"][1] else g("CELLRANGER_VERSION", ph("Cell Ranger version")) }

# ---- numbers from the outputs ---------------------------------------------------
rt <- function(f) { p <- file.path(od, f); if (file.exists(p)) read.delim(p, check.names = FALSE) else NULL }
samples <- if (file.exists(file.path(prov, "samples_used.tsv"))) read.delim(file.path(prov, "samples_used.tsv")) else NULL
n_samples <- if (is.null(samples)) ph("n") else nrow(samples)
qc <- rt("03_qc/qc_summary.tsv")
cells_before <- if (!is.null(qc) && "cells_before" %in% names(qc)) sum(qc$cells_before) else ph("cells before QC")
cells_after  <- if (!is.null(qc) && "cells_after" %in% names(qc)) sum(qc$cells_after) else ph("cells after QC")
dbl <- rt("04_doublets/doublet_summary.tsv"); n_dbl <- if (!is.null(dbl) && "n_doublets" %in% names(dbl)) sum(dbl$n_doublets) else ph("doublets removed")
cl <- rt("05_cluster/cluster_by_sample_counts.tsv"); n_clusters <- if (!is.null(cl)) nrow(cl) else ph("k")
ann <- rt("06_markers/annotation_log_prefilled.tsv"); n_types <- if (!is.null(ann) && "celltype" %in% names(ann)) length(unique(na.omit(ann$celltype[ann$celltype != ""]))) else ph("n cell types")
de <- rt("07_de/de_summary.tsv"); if (!is.null(de) && "n_sig_padj05" %in% names(de)) de$n_sig <- de$n_sig_padj05   # column name before v0.12
de_line <- if (!is.null(de) && "n_sig" %in% names(de)) sprintf(" In total %s genes were differentially expressed (padj < %s) across %s cell types.", sum(de$n_sig, na.rm = TRUE), if ("alpha" %in% names(de)) de$alpha[1] else g("DE_ALPHA", "0.05"), length(unique(de$celltype))) else ""
set_or <- function(k, d) { v <- g(k); if (is.na(v)) d else v }

# ---- the text -------------------------------------------------------------------
doublet_tool <- switch(set_or("DOUBLET_METHOD", "scdblfinder"), scrublet = sprintf("Scrublet (v%s)", ph("Scrublet version")), both = sprintf("scDblFinder (v%s) and Scrublet, keeping cells called singlets by both", pkgv("scDblFinder")), sprintf("scDblFinder (v%s)", pkgv("scDblFinder")))
norm <- switch(set_or("NORM_METHOD", "lognorm"), sct = sprintf("SCTransform (v%s)", pkgv("sctransform")), scran = sprintf("scran pooling size factors (v%s) followed by log transformation", pkgv("scran")), "log-normalisation (scale factor 10,000)")
integ <- switch(set_or("INTEGRATION_METHOD", "harmony"), cca = "Seurat CCA anchors", rpca = "Seurat reciprocal-PCA anchors", none = "no integration (samples were merged)", sprintf("Harmony (v%s)", pkgv("harmony")))
counter <- if (set_or("COUNTER", "cellranger") == "starsolo") sprintf("STARsolo (STAR v%s; CB/UMI matching Cell Ranger, EmptyDrops_CR cell calling, introns included)", toolv("star")) else sprintf("Cell Ranger (v%s; `cellranger count` with introns %s, expected %s cells per sample)", crv, if (set_or("CR_INCLUDE_INTRONS", "true") == "true") "included" else "excluded", set_or("EXPECT_CELLS", ph("n")))
qc_caps <- sprintf("%s–%s genes, fewer than %s UMIs and under %s%% mitochondrial reads", set_or("QC_MIN_GENES", ph("min")), set_or("QC_MAX_GENES", ph("max")), set_or("QC_MAX_COUNTS", ph("max UMIs")), set_or("QC_MAX_MITO", ph("mt")))
qc_mode <- if (set_or("QC_MODE", "fixed") == "mad") sprintf("adaptive thresholds (%s median absolute deviations per sample)", set_or("QC_MADS", "3")) else sprintf("fixed thresholds (%s)", qc_caps)
wg <- if (set_or("WGCNA_MODE", "samples") == "cells") sprintf(" Gene co-expression networks were built on up to %s cells and the %s most variable genes with WGCNA (v%s; biweight midcorrelation, signed network, soft-thresholding power %s, dynamic tree cut with deepSplit %s and minimum module size %s, modules merged at eigengene dissimilarity %s); module–cell-type associations were tested as t-statistics of module eigengene scores with %s label permutations and Benjamini–Hochberg correction.", set_or("WGCNA_MAX_CELLS", "20000"), set_or("WGCNA_N_GENES", "3000"), pkgv("WGCNA"), set_or("WGCNA_POWER", "auto"), set_or("WGCNA_DEEP_SPLIT", "2"), set_or("WGCNA_MIN_MODULE", "15"), set_or("WGCNA_MERGE_CUT", "0.3"), set_or("WGCNA_PERMUTATIONS", "1000")) else ""
cyto <- if (set_or("CYTOTRACE", "0") == "1") sprintf(" Differentiation potential was scored with CytoTRACE2 (v%s).", pkgv("CytoTRACE2")) else ""
xs <- if (set_or("CROSS_SPECIES_DE", "0") == "1") sprintf(" For cross-species comparisons, matrices were renamed to shared ortholog symbols (1:1 orthologs from %s), integrated with %s, and genes were tested per matched cluster between species with Wilcoxon rank-sum tests on %s cells per species (padj < 0.05, |log2 fold change| > 1).", basename(set_or("ORTHOLOG_TABLE", ph("ortholog table"))), set_or("CROSS_SPECIES_METHOD", "Seurat CCA anchors"), set_or("CROSS_SPECIES_N", "100")) else ""
kegg <- if (set_or("KEGG", "0") == "1") sprintf(" KEGG pathways were assigned through %s orthologs (KEGG REST, organism %s)%s%s.", set_or("KEGG_VIA", "dre"), set_or("KEGG_VIA", "dre"), if (set_or("KEGG_METHOD", "ora") == "gage") sprintf(" and tested with GAGE (v%s) on the ranked fold changes", pkgv("gage")) else "", if (set_or("PATHVIEW", "0") == "1") sprintf(", with the top pathways drawn by Pathview (v%s)", pkgv("pathview")) else "") else ""
ambient <- switch(set_or("AMBIENT", if (set_or("SOUPX", "1") == "1") "soupx" else "none"), cellbender = sprintf("Ambient RNA was removed with CellBender remove-background (v%s; FPR %s, %s epochs).", ph("CellBender version"), set_or("CELLBENDER_FPR", "0.01"), set_or("CELLBENDER_EPOCHS", "150")), soupx = sprintf("Ambient RNA was estimated and removed with SoupX (v%s).", pkgv("SoupX")), "Ambient RNA was not corrected.")
hvg <- switch(set_or("HVG_METHOD", "vst"), deviance = "by multinomial deviance (scry)", pearson = "by Pearson residual variance (sctransform)", "by variance-stabilised dispersion (Seurat vst)")
sketch <- if (as.numeric(set_or("SKETCH_N", "0")) > 0) sprintf(" Integration and clustering were run on a leverage-score sketch of %s cells (Seurat v5 SketchData) and projected onto all cells.", g("SKETCH_N")) else ""
annot <- switch(set_or("ANNOTATION_METHOD", "markers"), transfer = sprintf(" Labels were transferred from %s (Seurat TransferData; a cluster took a label when at least %s of its cells agreed) and checked against marker genes", basename(set_or("ANNOTATION_REFERENCE", ph("reference"))), set_or("ANNOTATION_MIN_FRACTION", "0.5")), celltypist = sprintf(" Cells were labelled with CellTypist (model %s) and clusters checked against marker genes", basename(set_or("CELLTYPIST_MODEL", ph("model")))), " with marker genes")
de_opts <- paste0(
  sprintf(" Genes were kept when %s (%s tested).", switch(set_or("DE_FILTER", "cpm"), filterbyexpr = "they passed edgeR filterByExpr", total = "their total count was at least 10", sprintf("their CPM exceeded %s in at least %s samples", set_or("DE_MIN_CPM", "2"), if (set_or("DE_MIN_SAMPLES", "0") == "0") "the smallest group's number of" else g("DE_MIN_SAMPLES"))), if (!is.null(de) && "n_tested" %in% names(de)) sum(de$n_tested[!duplicated(de$celltype)], na.rm = TRUE) else ph("n")),
  if (!is.na(g("DE_BLOCK"))) sprintf(" %s was included as a %s effect.", g("DE_BLOCK"), if (set_or("DE_METHOD", "deseq2") == "limma") "random (duplicateCorrelation)" else "fixed") else "",
  if (!is.na(g("DE_INTERACTIONS"))) sprintf(" Interaction terms (%s) were tested%s.", g("DE_INTERACTIONS"), if (set_or("DE_INTERACTION_RESIDUALS", "0") == "1") sprintf(", and genes whose effect in one level fell in the outer %s%% of the residuals of the other were listed", as.numeric(set_or("DE_INTERACTION_TAIL", "0.0125")) * 200) else "") else "",
  if (set_or("DE_SVA", "0") != "0") sprintf(" %s surrogate variables (svaseq) were added to the design.", g("DE_SVA")) else "",
  if (set_or("DE_PERMANOVA", "0") == "1") sprintf(" Variance in whole-sample profiles was partitioned among design terms by perMANOVA on Bray–Curtis distances (vegan adonis2, 999 permutations) with a dispersion test (betadisper).") else "",
  if (!is.na(g("SEX_CHROM"))) sprintf(" Sample sex was checked against genes on %s.", g("SEX_CHROM")) else "")
traj <- if (set_or("TRAJECTORY_METHOD", "slingshot") == "cellrank") sprintf(" and fate probabilities, macrostates and driver genes with CellRank 2 (v%s)", ph("CellRank version")) else ""
grn <- switch(set_or("GRN_METHOD", "none"), scenic = sprintf(" Gene regulatory networks were inferred with pySCENIC (v%s; GRNBoost2, cisTarget with %s, AUCell) and regulon activity averaged per cell type.", ph("pySCENIC version"), basename(set_or("GRN_RANKING_DB", ph("ranking database")))), pando = sprintf(" Gene regulatory networks were inferred from the Multiome object with Pando (v%s; %s genes, modules at FDR %s).", pkgv("Pando"), set_or("GRN_N_GENES", "3000"), set_or("DE_ALPHA", "0.05")), "")
txt <- c(
  sprintf("# Methods draft: %s", basename(run)),
  sprintf("_Generated by tools/methods_text.R on %s from %s. Pipeline v%s (commit %s). Edit everything in ‹angle brackets›; check every number against the run report._", format(Sys.Date()), prov, pipe_ver, pipe_commit), "",
  sprintf("**Single-cell RNA-seq.** %s of %s (%s) were %s and libraries were prepared on the 10x Genomics Chromium platform (%s) and sequenced on %s at the University of Oregon Genomics and Cell Characterization Core Facility.",
          ph("Tissue"), ph("species, stage"), sprintf("%s samples: %s", n_samples, if (!is.null(samples) && "condition" %in% names(samples)) paste(names(table(samples$condition)), table(samples$condition), sep = " = ", collapse = ", ") else ph("design")), ph("dissociated how"), set_or("CHEMISTRY", ph("chemistry")), ph("instrument")), "",
  sprintf("**Processing.** Reads were aligned to the %s genome (%s) and counted with %s. %s Cells were kept with %s%s; %s cells of %s passed. Doublets were identified with %s and removed (%s cells). Counts were normalised by %s, the %s most variable genes were selected %s, and samples were integrated with %s%s on %s principal components.%s Clusters were found with the Louvain algorithm at resolution %s (%s clusters)%s, and annotated%s%s (%s cell types).",
          set_or("SPECIES", ph("species")), basename(set_or("GENOME_FASTA", ph("assembly accession"))), counter, ambient, qc_mode, if (!is.na(g("STRESS_GENES_TSV"))) " and a dissociation-stress score (van den Brink et al. 2017) was recorded per cell" else "", cells_after, cells_before, doublet_tool, n_dbl, norm, set_or("N_HVG", "2000"), hvg, integ, if (!is.na(g("INTEGRATION_GROUP"))) sprintf(" (batch = %s)", g("INTEGRATION_GROUP")) else "", set_or("N_PCS", ph("n PCs")), sketch, set_or("CLUSTER_RES", ph("res")), n_clusters, if (set_or("PC_SWEEP", "") != "") sprintf(" after a sweep over %s principal components", g("PC_SWEEP")) else "", annot, if (!is.na(g("CONSERVED_MARKERS_BY"))) sprintf(" (FindAllMarkers and FindConservedMarkers across %s)", g("CONSERVED_MARKERS_BY")) else " (FindAllMarkers, Wilcoxon)", n_types), "",
  sprintf("**Differential expression and composition.** Pseudobulk counts per sample and cell type were tested with %s (design %s; FDR %s)%s%s%s Differential abundance of cell neighbourhoods was tested with miloR (v%s; k = %s, %s PCs, spatial FDR < 0.1).",
          switch(set_or("DE_METHOD", "deseq2"), edger = sprintf("edgeR quasi-likelihood (v%s)", pkgv("edgeR")), limma = sprintf("limma-voom (v%s)", pkgv("limma")), sprintf("DESeq2 (v%s, Wald tests, apeglm shrinkage)", pkgv("DESeq2"))), set_or("DESIGN", ph("design")), set_or("DE_ALPHA", "0.05"), de_opts, de_line, kegg, pkgv("miloR"), set_or("MILO_K", "30"), set_or("N_PCS", ph("n"))), "",
  sprintf("**Networks, trajectories and enrichment.**%s Trajectories were inferred with Slingshot (v%s) from %s%s%s. Spliced and unspliced counts were obtained with velocyto and RNA velocity estimated with scVelo (%s model). Functional annotation used %s and enrichment used clusterProfiler (v%s; GO over-representation and GSEA%s).%s",
          wg, pkgv("slingshot"), set_or("TRAJ_START", ph("start cluster")), traj, cyto, set_or("VELO_MODE", "stochastic"), if (set_or("GO_SOURCE", "eggnog") == "ensembl") sprintf("Ensembl (biomaRt, %s)", set_or("GO_ENSEMBL_DATASET", ph("dataset"))) else sprintf("eggNOG-mapper (v%s)", toolv("eggnog-mapper")), pkgv("clusterProfiler"), if (!is.na(g("GENE_SETS_GMT"))) sprintf(", plus gene sets from %s", basename(g("GENE_SETS_GMT"))) else "", paste0(xs, grn)), "",
  sprintf("**Computing and reproducibility.** Analyses ran on the University of Oregon Talapas HPC cluster (PIRG %s) with the Cresko Lab bulk and single cell analysis workflow v%s (commit %s; https://github.com/wcresko/lab_rnaseq_atacseq) in R %s (Seurat v%s). The configuration, sample sheet, software lockfile and sessionInfo of this run are in `%s`.",
          set_or("PIRG", "nereus"), pipe_ver, pipe_commit, rver, pkgv("Seurat"), "analysis/provenance/"), "",
  sprintf("**Data availability.** Raw reads and count matrices: GEO %s. Annotated objects, tables and the ortholog table: Dryad %s (packaged with `tools/package_results.sh`).", ph("GSE…"), ph("DOI")), "",
  "## Settings this draft was built from", "", "| Setting | Value |", "|---|---|",
  sprintf("| `%s` | `%s` |", names(cfg)[names(cfg) %in% c("SPECIES", "CHEMISTRY", "EXPECT_CELLS", "COUNTER", "QC_MODE", "QC_MIN_GENES", "QC_MAX_GENES", "QC_MAX_COUNTS", "QC_MAX_MITO", "DOUBLET_METHOD", "NORM_METHOD", "N_HVG", "N_PCS", "INTEGRATION_METHOD", "INTEGRATION_GROUP", "CLUSTER_RES", "PC_SWEEP", "DESIGN", "DE_FACTOR", "DE_METHOD", "DE_ALPHA", "DE_FILTER", "DE_BLOCK", "DE_INTERACTIONS", "DE_PERMANOVA", "DE_SVA", "AMBIENT", "HVG_METHOD", "SKETCH_N", "ANNOTATION_METHOD", "TRAJECTORY_METHOD", "GRN_METHOD", "KEGG_METHOD", "GO_SOURCE", "SEED", "MILO_K", "WGCNA_MODE", "CYTOTRACE", "KEGG", "CROSS_SPECIES_DE", "TRAJ_START")], cfg[names(cfg) %in% c("SPECIES", "CHEMISTRY", "EXPECT_CELLS", "COUNTER", "QC_MODE", "QC_MIN_GENES", "QC_MAX_GENES", "QC_MAX_COUNTS", "QC_MAX_MITO", "DOUBLET_METHOD", "NORM_METHOD", "N_HVG", "N_PCS", "INTEGRATION_METHOD", "INTEGRATION_GROUP", "CLUSTER_RES", "PC_SWEEP", "DESIGN", "DE_FACTOR", "DE_METHOD", "DE_ALPHA", "DE_FILTER", "DE_BLOCK", "DE_INTERACTIONS", "DE_PERMANOVA", "DE_SVA", "AMBIENT", "HVG_METHOD", "SKETCH_N", "ANNOTATION_METHOD", "TRAJECTORY_METHOD", "GRN_METHOD", "KEGG_METHOD", "GO_SOURCE", "SEED", "MILO_K", "WGCNA_MODE", "CYTOTRACE", "KEGG", "CROSS_SPECIES_DE", "TRAJ_START")]), "",
  "Citations for every tool named here are in `references.bib` (see Learn → Writing the methods).")
dir.create(dirname(out), showWarnings = FALSE, recursive = TRUE); writeLines(txt, out)
cat("wrote", out, "\n"); cat("placeholders left to fill:", length(gregexpr("‹", paste(txt, collapse = ""))[[1]]), "\n")
