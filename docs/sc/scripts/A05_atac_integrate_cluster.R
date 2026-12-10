# A05_atac_integrate_cluster.R — TF-IDF normalization, LSI, Harmony across
# samples, clustering, UMAP. (Workshop Module 16.)
#
# In plain words:
#   The ATAC version of normalise, reduce, integrate and cluster. The methods
#   differ from RNA because the data are almost binary: TF-IDF weighting instead
#   of log-normalisation, LSI instead of PCA (with the depth-driven first
#   component dropped), then Harmony, clustering and UMAP. Optionally re-calls
#   peaks per cluster so rare cell types keep theirs.
#
# In:  ${ATAC_DATA}/A04_dedoub.rds   Out: ${ATAC_DATA}/A05_integrated.rds, ${ATAC_OUT}/A05_cluster/
#
# ATAC_PEAKS=macs3: after a first clustering, peaks are re-called PER CLUSTER
# with MACS3 (Signac CallPeaks), the union replaces the Cell Ranger peak set,
# counts are rebuilt from the fragment files, and LSI/Harmony/clustering are
# run again on the new peaks. Cell Ranger calls peaks on all cells together and
# misses peaks specific to rare cell types; per-cluster calling recovers them.

source("wf_common.R"); source("wf_atac.R")
suppressPackageStartupMessages(library(harmony))
od  <- outdir("A05_cluster")
obj <- readRDS(file.path(DATA, "A04_dedoub.rds"))
n_lsi <- evn("ATAC_N_LSI", 30); res <- evn("ATAC_CLUSTER_RES", 0.5)
peaks_mode <- tolower(ev("ATAC_PEAKS", "cellranger"))

# One pass of TF-IDF -> LSI -> (drop component 1) -> Harmony -> clusters -> UMAP
lsi_cluster <- function(obj, tag = "") {
  obj <- RunTFIDF(obj)                       # weight each peak by specificity, normalise depth
  obj <- FindTopFeatures(obj, min.cutoff = "q5")
  obj <- RunSVD(obj, n = max(n_lsi, 30))
  # LSI components that track sequencing depth, not biology, are dropped: every component
  # whose |correlation| with the per-cell fragment count exceeds ATAC_DEPTHCOR_MAX
  # (component 1 nearly always; the choice is written to lsi_depth_correlation.tsv)
  safe_plot(save_plot(DepthCor(obj), file.path(od, paste0("lsi_depth_correlation", tag, ".pdf")), w = 8, h = 5))
  emb <- Embeddings(obj, "lsi")[, seq_len(n_lsi), drop = FALSE]
  depth <- obj@meta.data[[paste0("nCount_", DefaultAssay(obj))]]
  if (is.null(depth)) depth <- Matrix::colSums(LayerData(obj, layer = "counts"))
  rr <- apply(emb, 2, function(x) cor(x, log10(depth + 1)))
  drop_max <- evn("ATAC_DEPTHCOR_MAX", 0.7)
  dropped <- which(abs(rr) > drop_max); if (!1 %in% dropped && abs(rr[1]) > 0.5) dropped <- c(1, dropped)
  write_tsv(data.frame(component = seq_len(n_lsi), cor_with_depth = round(rr, 3), kept = !(seq_len(n_lsi) %in% dropped)),
            file.path(od, paste0("lsi_depth_correlation", tag, ".tsv")))
  msg("LSI components dropped for depth correlation (|r| >", drop_max, "):", if (length(dropped)) paste(dropped, collapse = ", ") else "none")
  dims <- setdiff(seq_len(n_lsi), dropped)
  obj <- RunHarmony(obj, group.by.vars = "sample", reduction.use = "lsi",
                    dims.use = dims, assay.use = DefaultAssay(obj), project.dim = FALSE)
  hd <- seq_along(dims)
  obj <- FindNeighbors(obj, reduction = "harmony", dims = hd)
  obj <- FindClusters(obj, resolution = res, algorithm = 3)   # SLM, as in Signac vignettes
  obj <- RunUMAP(obj, reduction = "harmony", dims = hd)
  obj
}

obj <- lsi_cluster(obj, tag = if (peaks_mode == "macs3") "_pass1" else "")

if (peaks_mode == "macs3") {
  macs <- Sys.which("macs3"); if (!nzchar(macs)) macs <- Sys.which("macs2")
  if (!nzchar(macs)) stop("ATAC_PEAKS=macs3 but neither macs3 nor macs2 is on PATH (conda env)")
  msg("pass 1:", length(levels(obj)), "clusters; calling peaks per cluster with", macs)
  gsize <- ev("ATAC_GENOME_SIZE")
  if (!nzchar(gsize)) {
    fa <- atac_genome(); gsize <- round(0.8 * sum(as.numeric(GenomeInfoDb::seqlengths(fa))))
    msg("effective genome size (0.8 x FASTA length):", gsize)
  }
  peaks <- CallPeaks(obj, group.by = "seurat_clusters", macs2.path = macs,
                     effective.genome.size = as.numeric(gsize),
                     outdir = file.path(od, "macs3"), cleanup = FALSE)
  peaks <- GenomicRanges::reduce(peaks)
  peaks <- peaks[!as.character(GenomeInfoDb::seqnames(peaks)) %in% atac_non_nuclear()]
  w <- GenomicRanges::width(peaks); peaks <- peaks[w > 20 & w < 10000]
  msg(length(peaks), "MACS3 peaks (union over clusters) vs", nrow(obj), "Cell Ranger peaks")
  # recount every cell on the new peak set from the fragment files
  frags <- Fragments(obj)
  counts <- FeatureMatrix(fragments = frags, features = peaks, cells = colnames(obj))
  obj[["macs3"]] <- CreateChromatinAssay(counts, fragments = frags,
                                         annotation = Annotation(obj), sep = c("-", "-"))
  DefaultAssay(obj) <- "macs3"
  obj$nCount_macs3_peaks <- Matrix::colSums(counts)
  obj <- lsi_cluster(obj, tag = "_macs3")
  msg("pass 2 on MACS3 peaks:", length(levels(obj)), "clusters")
  # downstream steps use DefaultAssay; keep the Cell Ranger assay for reference
  rtracklayer::export(peaks, file.path(od, "macs3_peaks_union.bed"))
}

safe_plot(save_plot(DimPlot(obj, label = TRUE) + NoLegend(), file.path(od, "umap_clusters.pdf")))
safe_plot(save_plot(DimPlot(obj, group.by = "sample"),    file.path(od, "umap_by_sample.pdf")))
safe_plot(save_plot(DimPlot(obj, group.by = "condition"), file.path(od, "umap_by_condition.pdf")))
safe_plot(save_plot(FeaturePlot(obj, c("nCount_peaks", "TSS.enrichment")), file.path(od, "umap_qc.pdf"), w = 12, h = 5))
tab <- as.data.frame.matrix(table(Idents(obj), obj$sample))
write_tsv(tab, file.path(od, "cluster_by_sample_counts.tsv"), rownames_as = "cluster")

msg("clusters:", length(levels(obj)), "at resolution", res, "| peaks:", peaks_mode, "| assay:", DefaultAssay(obj))
saveRDS(obj, file.path(DATA, "A05_integrated.rds"))
msg("wrote", file.path(DATA, "A05_integrated.rds"))
