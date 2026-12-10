# J02_multiome_wnn.R — joint analysis of 10x Multiome (RNA + ATAC from the SAME
# nucleus) with weighted nearest neighbours (WNN). Submit by hand with
# join_multiome.sbatch after cellranger-arc count has run for every sample.
#
# In plain words:
#   For 10x Multiome libraries, where every nucleus has both RNA and ATAC: joins
#   the two measurements with weighted nearest neighbours so clusters and the
#   UMAP use both, then annotates from the RNA side.
#
# In:  ${MULTIOME_DIR}/<sample_id>/outs/{filtered_feature_bc_matrix.h5,
#      atac_fragments.tsv.gz, atac_peaks.bed}; ${MULTIOME_SAMPLES_TSV}
# Out: ${ATAC_DATA}/J02_multiome.rds, ${ATAC_OUT}/J02_multiome/
#
# Steps: load both modalities per sample; QC on both (RNA genes/mito, ATAC
# fragments/TSS/nucleosome); union peak set across samples; RNA: LogNormalize,
# PCA, Harmony; ATAC: TF-IDF, LSI (drop 1), Harmony; WNN graph from both
# Harmony embeddings; clusters + UMAP on the WNN graph; markers from RNA; the
# object is ready for LinkPeaks against measured expression (A09 picks it up).
# Hao et al. 2021 (WNN); Signac multiome vignette. NOT YET RUN on Talapas.

source("wf_common.R"); source("wf_atac.R")
suppressPackageStartupMessages(library(harmony))
od <- outdir("J02_multiome")
mdir <- ev("MULTIOME_DIR"); stopifnot(nzchar(mdir), dir.exists(mdir))
st <- read.delim(ev("MULTIOME_SAMPLES_TSV"), stringsAsFactors = FALSE)
stopifnot(all(c("sample_id", "condition", "replicate") %in% names(st)))
anno <- atac_annotation(); non_nuc <- atac_non_nuclear()
n_pcs <- evn("N_PCS", 30); n_lsi <- evn("ATAC_N_LSI", 30); res <- evn("CLUSTER_RES", 0.5)
min_feat <- evn("QC_MIN_FEATURES", 300); max_mt <- evn("QC_MAX_MT", 0); mito_pat <- ev("MITO_PATTERN")
min_frags <- evn("ATAC_MIN_FRAGS", 1000); min_tss <- evn("ATAC_MIN_TSS", 2); max_nuc <- evn("ATAC_MAX_NUC", 4)
test_mode <- evn("TEST_MODE", 0) == 1; test_cells <- evn("TEST_CELLS", 500)

outs <- function(sid) file.path(mdir, sid, "outs")
# union peak set
peaks <- lapply(st$sample_id, function(sid) {
  p <- read.table(file.path(outs(sid), "atac_peaks.bed"), comment.char = "#")[, 1:3]
  names(p) <- c("chr", "start", "end"); GenomicRanges::makeGRangesFromDataFrame(p) })
combined <- GenomicRanges::reduce(do.call(c, unname(peaks)))
w <- GenomicRanges::width(combined); combined <- combined[w > 20 & w < 10000]
combined <- combined[!as.character(GenomeInfoDb::seqnames(combined)) %in% non_nuc]
msg(length(combined), "peaks in the union set")

objs <- list(); qc_rows <- list()
for (i in seq_len(nrow(st))) {
  sid <- st$sample_id[i]; msg("loading", sid)
  h5 <- Read10X_h5(file.path(outs(sid), "filtered_feature_bc_matrix.h5"))
  rna <- h5[["Gene Expression"]]
  cells <- colnames(rna)
  frag <- CreateFragmentObject(file.path(outs(sid), "atac_fragments.tsv.gz"), cells = cells)
  counts <- FeatureMatrix(fragments = frag, features = combined, cells = cells)
  obj <- CreateSeuratObject(rna, assay = "RNA", project = sid, min.cells = 3)
  obj[["peaks"]] <- CreateChromatinAssay(counts[, colnames(obj)], fragments = frag,
                                         annotation = anno, sep = c("-", "-"))
  obj$sample <- sid; obj$condition <- st$condition[i]; obj$replicate <- st$replicate[i]
  obj$percent.mt <- if (nzchar(mito_pat)) PercentageFeatureSet(obj, pattern = mito_pat, assay = "RNA") else 0
  DefaultAssay(obj) <- "peaks"
  obj <- NucleosomeSignal(obj); obj <- TSSEnrichment(obj)
  obj <- RenameCells(obj, new.names = paste(sid, sub("-\\d+$", "", colnames(obj)), sep = "_"))
  n0 <- ncol(obj)
  keep <- obj$nFeature_RNA >= min_feat & obj$nCount_peaks >= min_frags &
          obj$TSS.enrichment >= min_tss & obj$nucleosome_signal <= max_nuc
  if (max_mt > 0) keep <- keep & obj$percent.mt <= max_mt
  keep[is.na(keep)] <- FALSE
  obj <- obj[, keep]
  if (test_mode && ncol(obj) > test_cells) { set.seed(SEED); obj <- obj[, sample(colnames(obj), test_cells)] }
  qc_rows[[sid]] <- data.frame(sample = sid, cells_called = n0, cells_kept = ncol(obj),
    median_genes = median(obj$nFeature_RNA), median_frags = median(obj$nCount_peaks),
    median_TSS = round(median(obj$TSS.enrichment), 2))
  objs[[sid]] <- obj
}
write_tsv(bind_rows(qc_rows), file.path(od, "qc_summary.tsv"))
obj <- if (length(objs) > 1) merge(objs[[1]], objs[-1]) else objs[[1]]

# RNA side
DefaultAssay(obj) <- "RNA"
obj <- NormalizeData(obj) |> FindVariableFeatures(nfeatures = 2000) |> ScaleData() |> RunPCA(npcs = max(n_pcs, 50))
if (length(objs) > 1) {
  obj <- IntegrateLayers(obj, method = HarmonyIntegration, orig.reduction = "pca",
                         new.reduction = "harmony_rna", verbose = FALSE)
  obj <- JoinLayers(obj)
} else obj[["harmony_rna"]] <- CreateDimReducObject(Embeddings(obj, "pca"), key = "harmonyrna_", assay = "RNA")
# ATAC side
DefaultAssay(obj) <- "peaks"
obj <- RunTFIDF(obj) |> FindTopFeatures(min.cutoff = "q5") |> RunSVD(n = max(n_lsi, 30))
obj <- RunHarmony(obj, group.by.vars = "sample", reduction.use = "lsi", dims.use = 2:n_lsi,
                  assay.use = "peaks", project.dim = FALSE, reduction.save = "harmony_atac")
# WNN
obj <- FindMultiModalNeighbors(obj, reduction.list = list("harmony_rna", "harmony_atac"),
                               dims.list = list(1:n_pcs, 1:(n_lsi - 1)))
obj <- RunUMAP(obj, nn.name = "weighted.nn", reduction.name = "wnn.umap", reduction.key = "wnnUMAP_")
obj <- FindClusters(obj, graph.name = "wsnn", algorithm = 3, resolution = res)
obj$celltype <- paste0("C", as.character(Idents(obj)))
map_file <- ev("ATAC_CELLTYPE_MAP")
if (nzchar(map_file) && file.exists(map_file)) {
  cmap <- read.delim(map_file, stringsAsFactors = FALSE)
  lk <- setNames(cmap[[2]], as.character(cmap[[1]])); lab <- unname(lk[as.character(Idents(obj))])
  obj$celltype[!is.na(lab)] <- lab[!is.na(lab)]
}
safe_plot(save_plot(DimPlot(obj, reduction = "wnn.umap", label = TRUE) + NoLegend(), file.path(od, "wnn_umap_clusters.pdf")))
safe_plot(save_plot(DimPlot(obj, reduction = "wnn.umap", group.by = "sample"), file.path(od, "wnn_umap_by_sample.pdf")))
safe_plot(save_plot(VlnPlot(obj, "RNA.weight", group.by = "celltype", pt.size = 0) + NoLegend(),
                    file.path(od, "wnn_rna_weight_by_cluster.pdf"), w = 10, h = 5))
# markers from RNA (the interpretable modality)
DefaultAssay(obj) <- "RNA"
mk <- FindAllMarkers(obj, only.pos = TRUE, min.pct = 0.25, logfc.threshold = 0.25)
write_tsv(mk |> group_by(cluster) |> slice_max(avg_log2FC, n = 20) |> ungroup(),
          file.path(od, "rna_markers_top20_per_cluster.tsv"))
# gene activity for completeness
DefaultAssay(obj) <- "peaks"
safe_plot({ ga <- GeneActivity(obj); obj[["ACTIVITY"]] <- CreateAssayObject(counts = ga) })

msg(length(levels(obj)), "WNN clusters")
saveRDS(obj, file.path(DATA, "J02_multiome.rds"))
msg("wrote", file.path(DATA, "J02_multiome.rds"))
