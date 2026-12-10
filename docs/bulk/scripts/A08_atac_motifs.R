# A08_atac_motifs.R — transcription-factor motifs: which motifs are enriched
# in each cell type's marker peaks, and per-cell motif activity (chromVAR).
# (Workshop Module 16.)
#
# In plain words:
#   Looks inside the peaks for transcription factor binding motifs: which motifs
#   are over-represented in each cluster's peaks, and how active each motif is
#   in each nucleus (chromVAR). This is how an ATAC cluster becomes a hypothesis
#   about which regulators drive it.
#
# Motif source (ATAC_MOTIF_SOURCE):
#   jaspar  JASPAR 2020 CORE for ATAC_JASPAR_TAXGROUP (vertebrates for fish;
#           insects is the closest group for Daphnia). Few crustacean entries.
#   cisbp   CIS-BP motifs (direct + inferred) for TFs that have an ortholog in
#           this species, built by tools/cisbp_to_pfm.R into
#           ${ATAC_CISBP_DIR}/cisbp_${SPECIES}.rds. Closer to the real binding
#           preferences for invertebrates; names are the species' own TF genes.
# In:  ${ATAC_DATA}/A06_annotated.rds   Out: ${ATAC_DATA}/A08_motifs.rds, ${ATAC_OUT}/A08_motifs/

source("wf_common.R"); source("wf_atac.R")
suppressPackageStartupMessages({ library(TFBSTools); library(motifmatchr) })
od  <- outdir("A08_motifs")
obj <- readRDS(file.path(DATA, "A06_annotated.rds"))
peak_assay <- if ("macs3" %in% Assays(obj)) "macs3" else "peaks"
DefaultAssay(obj) <- peak_assay
genome <- atac_genome()
source_m <- tolower(ev("ATAC_MOTIF_SOURCE", "jaspar"))

# Peaks on contigs missing from the FASTA (shouldn't happen) would break getSeq.
keep <- as.character(GenomeInfoDb::seqnames(granges(obj))) %in% GenomeInfoDb::seqnames(GenomeInfoDb::seqinfo(genome))
if (!all(keep)) { msg(sum(!keep), "peaks on contigs absent from the FASTA were dropped"); obj <- obj[rownames(obj)[keep], ] }

if (source_m == "cisbp") {
  pf <- file.path(ev("ATAC_CISBP_DIR"), paste0("cisbp_", ev("SPECIES"), ".rds"))
  if (!file.exists(pf)) stop("ATAC_MOTIF_SOURCE=cisbp but ", pf, " is missing - run tools/cisbp_to_pfm.R first")
  pfm <- readRDS(pf)
  msg(length(pfm), "CIS-BP motifs matched to", ev("SPECIES"), "TFs")
} else {
  suppressPackageStartupMessages(library(JASPAR2020))
  pfm <- getMatrixSet(JASPAR2020, opts = list(collection = "CORE",
           tax_group = ev("ATAC_JASPAR_TAXGROUP", "vertebrates"), all_versions = FALSE))
  msg(length(pfm), "JASPAR motifs for tax group", ev("ATAC_JASPAR_TAXGROUP", "vertebrates"))
}
obj <- AddMotifs(obj, genome = genome, pfm = pfm)
obj <- RegionStats(obj, genome = genome)     # GC content, for matched backgrounds
motif_names <- unname(vapply(pfm, name, character(1)))
names(motif_names) <- names(pfm)

# Motif enrichment in each cell type's marker peaks (from A06's table)
pm <- read.delim(file.path(OUT, "A06_markers", "peak_markers.tsv"), stringsAsFactors = FALSE)
enr <- list()
for (cl in unique(pm$cluster)) {
  feats <- pm$gene[pm$cluster == cl & pm$p_val_adj < 0.05]
  feats <- intersect(feats, rownames(obj))
  if (length(feats) < 50) { msg("skip motif enrichment for cluster", cl, "- <50 marker peaks"); next }
  e <- FindMotifs(obj, features = feats)
  e$cluster <- cl; enr[[as.character(cl)]] <- e
  write_tsv(head(e, 20), file.path(od, paste0("top_motifs_", gsub("[^A-Za-z0-9]", "_", cl), ".tsv")))
}
if (length(enr)) {
  enr_df <- bind_rows(enr)
  write_tsv(enr_df, file.path(od, "motif_enrichment_by_cluster.tsv"))
}

# chromVAR: per-cell deviation in accessibility of each motif's peaks.
cv_ok <- tryCatch({
  obj <- RunChromVAR(obj, genome = genome); TRUE
}, error = function(e) { msg("chromVAR FAILED - continuing without it:", conditionMessage(e)); FALSE })
if (cv_ok) {
  DefaultAssay(obj) <- "chromvar"
  dm <- FindAllMarkers(obj, only.pos = TRUE, mean.fxn = rowMeans, fc.name = "avg_diff")
  if (nrow(dm) > 0) dm$motif_name <- motif_names[dm$gene]
  write_tsv(dm, file.path(od, "chromvar_markers.tsv"))
  DefaultAssay(obj) <- peak_assay
}
writeLines(c(paste0("ATAC_MOTIF_SOURCE=", source_m), paste0("n_motifs=", length(pfm)),
             paste0("ATAC_JASPAR_TAXGROUP=", ev("ATAC_JASPAR_TAXGROUP", "vertebrates"))),
           file.path(od, "motif_settings_used.txt"))

saveRDS(obj, file.path(DATA, "A08_motifs.rds"))
msg("wrote", file.path(DATA, "A08_motifs.rds"))
