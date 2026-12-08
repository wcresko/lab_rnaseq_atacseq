# A08_atac_motifs.R — transcription-factor motifs: which motifs are enriched
# in each cell type's marker peaks, and per-cell motif activity (chromVAR).
# (Workshop Module 16.) Motifs come from JASPAR (ATAC_JASPAR_TAXGROUP); for
# non-vertebrates the match to real binding preferences is weaker — see guide.
# In:  ${ATAC_DATA}/A06_annotated.rds   Out: ${ATAC_DATA}/A08_motifs.rds, ${ATAC_OUT}/A08_motifs/

source("wf_common.R"); source("wf_atac.R")
suppressPackageStartupMessages({ library(JASPAR2020); library(TFBSTools); library(motifmatchr) })
od  <- outdir("A08_motifs")
obj <- readRDS(file.path(DATA, "A06_annotated.rds"))
DefaultAssay(obj) <- "peaks"
genome <- atac_genome()

# Peaks on contigs missing from the FASTA (shouldn't happen) would break getSeq.
keep <- as.character(seqnames(granges(obj))) %in% seqnames(seqinfo(genome))
if (!all(keep)) msg(sum(!keep), "peaks on contigs absent from the FASTA were ignored")

pfm <- getMatrixSet(JASPAR2020, opts = list(collection = "CORE",
         tax_group = ev("ATAC_JASPAR_TAXGROUP", "vertebrates"), all_versions = FALSE))
msg(length(pfm), "JASPAR motifs for tax group", ev("ATAC_JASPAR_TAXGROUP", "vertebrates"))
obj <- AddMotifs(obj, genome = genome, pfm = pfm)
obj <- RegionStats(obj, genome = genome)     # GC content, for matched backgrounds

# Motif enrichment in each cell type's marker peaks (from A06's table)
pm <- read.delim(file.path(OUT, "A06_markers", "peak_markers.tsv"), stringsAsFactors = FALSE)
enr <- list()
for (cl in unique(pm$cluster)) {
  feats <- pm$gene[pm$cluster == cl & pm$p_val_adj < 0.05]
  if (length(feats) < 50) { msg("skip motif enrichment for cluster", cl, "- <50 marker peaks"); next }
  e <- FindMotifs(obj, features = feats)
  e$cluster <- cl; enr[[as.character(cl)]] <- e
  write.table(head(e, 20), file.path(od, paste0("top_motifs_", gsub("[^A-Za-z0-9]", "_", cl), ".tsv")),
              sep = "\t", quote = FALSE, row.names = FALSE)
}
if (length(enr)) {
  enr_df <- bind_rows(enr)
  write.table(enr_df, file.path(od, "motif_enrichment_by_cluster.tsv"), sep = "\t",
              quote = FALSE, row.names = FALSE)
}

# chromVAR: per-cell deviation in accessibility of each motif's peaks.
cv_ok <- tryCatch({
  obj <- RunChromVAR(obj, genome = genome); TRUE
}, error = function(e) { msg("chromVAR FAILED - continuing without it:", conditionMessage(e)); FALSE })
if (cv_ok) {
  DefaultAssay(obj) <- "chromvar"
  dm <- FindAllMarkers(obj, only.pos = TRUE, mean.fxn = rowMeans, fc.name = "avg_diff")
  if (nrow(dm) > 0) dm$motif_name <- unname(vapply(pfm, name, character(1))[dm$gene])
  write.table(dm, file.path(od, "chromvar_markers.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
  DefaultAssay(obj) <- "peaks"
}

saveRDS(obj, file.path(DATA, "A08_motifs.rds"))
msg("wrote", file.path(DATA, "A08_motifs.rds"))
