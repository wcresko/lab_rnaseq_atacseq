# A09_links_footprints.R — peak-gene links and TF footprints.
#
# In plain words:
#   Connects peaks to the genes they may regulate (peaks whose accessibility
#   tracks a gene's activity across nuclei) and looks for footprints, the small
#   dip in Tn5 cuts where a bound transcription factor protected the DNA.
#
# Runs from run_ATAC_steps.sbatch when ATAC_LINKS=1 (default).
# In:  ${ATAC_DATA}/A08_motifs.rds (+ ${ATAC_DATA}/J02_multiome.rds if present,
#      for links against measured RNA instead of gene activity)
# Out: ${ATAC_DATA}/A09_links.rds, ${ATAC_OUT}/A09_links/
#
# LinkPeaks: for every gene, which peaks within 500 kb have accessibility that
# correlates with the gene's expression across cells (Pearson, against a
# GC/accessibility-matched null)? With ATAC-only data "expression" is the gene
# activity score (A06), so links are weaker; with Multiome (J02) the RNA assay
# of the same nuclei is used. Links are candidate enhancer-gene pairs.
# Footprint: aggregate Tn5 cut-site profile around every instance of a motif,
# corrected for Tn5 sequence bias; a protected footprint at the motif centre
# with flanking accessibility suggests the TF is bound in that cell type.

source("wf_common.R"); source("wf_atac.R")
od  <- outdir("A09_links")
obj <- readRDS(file.path(DATA, "A08_motifs.rds"))
peak_assay <- if ("macs3" %in% Assays(obj)) "macs3" else "peaks"
DefaultAssay(obj) <- peak_assay
genome <- atac_genome()
n_fp <- evn("ATAC_FOOTPRINT_N", 6)

# ---- peak-gene links ------------------------------------------------------------
expr_assay <- "ACTIVITY"
mo <- file.path(DATA, "J02_multiome.rds")
if (file.exists(mo)) {
  msg("Multiome object found - linking peaks to measured RNA")
  m <- readRDS(mo)
  common <- intersect(colnames(obj), colnames(m))
  if (length(common) > 0.5 * ncol(obj)) {
    obj <- obj[, common]
    obj[["RNA"]] <- CreateAssayObject(counts = LayerData(m, assay = "RNA", layer = "counts")[, common])
    obj <- NormalizeData(obj, assay = "RNA"); expr_assay <- "RNA"
  } else msg("fewer than half the cells are shared with the Multiome object - using gene activity")
}
if (expr_assay == "ACTIVITY" && !"ACTIVITY" %in% Assays(obj)) stop("no ACTIVITY assay - run A06 first")

# genes to test: the most variable in the expression assay (speed)
DefaultAssay(obj) <- expr_assay
obj <- FindVariableFeatures(obj, nfeatures = min(3000, nrow(obj)))
genes <- VariableFeatures(obj)
DefaultAssay(obj) <- peak_assay
if (!"gc.percent" %in% colnames(obj[[peak_assay]]@meta.features)) obj <- RegionStats(obj, genome = genome)
obj <- LinkPeaks(obj, peak.assay = peak_assay, expression.assay = expr_assay,
                 genes.use = genes, distance = 5e5, min.cells = 10,
                 pvalue_cutoff = 0.05, score_cutoff = 0.05)
links <- as.data.frame(Links(obj))
if (nrow(links)) {
  links <- links[order(-abs(links$score)), ]
  write_tsv(links, file.path(od, "peak_gene_links.tsv"))
  gl <- links |> group_by(gene) |> summarise(n_links = n(), max_abs_score = max(abs(score))) |>
    arrange(desc(n_links))
  write_tsv(gl, file.path(od, "links_per_gene.tsv"))
  msg(nrow(links), "peak-gene links for", length(unique(links$gene)), "genes (expression:", expr_assay, ")")
  safe_plot({
    g <- gl$gene[1]
    save_plot(CoveragePlot(obj, region = g, features = g, expression.assay = expr_assay,
                           extend.upstream = 50000, extend.downstream = 50000, group.by = "celltype"),
              file.path(od, paste0("coverage_links_", gsub("[^A-Za-z0-9]", "_", g), ".pdf")), w = 12, h = 10)
  })
} else msg("no significant peak-gene links")

# ---- footprints for the top motifs of each cluster ---------------------------------
me <- file.path(OUT, "A08_motifs", "motif_enrichment_by_cluster.tsv")
fp_done <- character(0)
if (file.exists(me)) {
  enr <- read.delim(me, stringsAsFactors = FALSE)
  top <- enr |> filter(p.adjust < 0.05) |> group_by(cluster) |> slice_min(p.adjust, n = n_fp) |> ungroup()
  motifs <- unique(top$motif.name)
  if (length(motifs)) safe_plot({
    obj <- Footprint(obj, motif.name = motifs, genome = genome, in.peaks = TRUE)
    fp_done <- motifs
    for (i in seq(1, length(motifs), by = 6)) {
      mm <- motifs[i:min(i + 5, length(motifs))]
      save_plot(PlotFootprint(obj, features = mm, group.by = "celltype") + patchwork::plot_layout(ncol = 2),
                file.path(od, paste0("footprints_", i, ".pdf")), w = 14, h = 4 * ceiling(length(mm) / 2))
    }
    fd <- GetFootprintData(obj, features = motifs, group.by = "celltype")
    write_tsv(fd, file.path(od, "footprint_profiles.tsv"))
  })
  write_tsv(top, file.path(od, "footprinted_motifs.tsv"))
} else msg("no motif enrichment table from A08 - footprints skipped")

saveRDS(list(links = if (exists("links")) links else NULL, footprinted = fp_done,
             expression_assay = expr_assay), file.path(DATA, "A09_links.rds"))
saveRDS(obj, file.path(DATA, "A09_object.rds"))
msg("wrote", file.path(DATA, "A09_links.rds"))
