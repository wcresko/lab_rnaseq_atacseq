# BA05_bulk_atac_motifs.R - which transcription-factor motifs are enriched in
# the peaks that opened or closed (BA04)? Same motif source as the scATAC track
# (ATAC_MOTIF_SOURCE = jaspar | cisbp), hypergeometric test against GC-matched
# background peaks, in the style of Signac's FindMotifs.
#
# In plain words:
#   A region that becomes more accessible usually does so because a transcription
#   factor binds there. Counting which binding motifs are over-represented in the
#   changed peaks, compared with unchanged peaks of similar GC content, points at
#   the factors behind the difference. HOMER (findMotifsGenome.pl, bulk env) is the
#   de-novo alternative; the command is printed at the end for each BED.
#
# In:  ${BATAC_DATA}/BA04_da.rds, GENOME_FASTA, JASPAR2020 or ATAC_CISBP_DIR
# Out: ${BATAC_DATA}/BA05_motifs.rds, ${BATAC_OUT}/BA05_motifs/ (motifs_<contrast>_up.tsv, _down.tsv, barplots)

source("wf_common.R")
suppressPackageStartupMessages({ library(GenomicRanges); library(TFBSTools); library(motifmatchr); library(Biostrings) })
BATAC_DATA <- ev("BATAC_DATA", file.path(WORK, "analysis", "bulk_atac", "data"))
BATAC_OUT  <- ev("BATAC_OUT",  file.path(WORK, "analysis", "bulk_atac", "output"))
od <- file.path(BATAC_OUT, "BA05_motifs"); dir.create(od, recursive = TRUE, showWarnings = FALSE)
da <- readRDS(file.path(BATAC_DATA, "BA04_da.rds"))
if (!length(da$results)) { msg("no DA results - nothing to test"); saveRDS(NULL, file.path(BATAC_DATA, "BA05_motifs.rds")); quit(save = "no") }
fa <- ev("GENOME_FASTA"); if (!file.exists(paste0(fa, ".fai"))) Rsamtools::indexFa(fa); genome <- Rsamtools::FaFile(fa)
source_m <- tolower(ev("ATAC_MOTIF_SOURCE", "jaspar"))
if (source_m == "cisbp") {
  pf <- file.path(ev("ATAC_CISBP_DIR"), paste0("cisbp_", ev("SPECIES"), ".rds")); stopifnot(file.exists(pf)); pfm <- readRDS(pf)
} else { suppressPackageStartupMessages(library(JASPAR2020))
  pfm <- getMatrixSet(JASPAR2020, opts = list(collection = "CORE", tax_group = ev("ATAC_JASPAR_TAXGROUP", "vertebrates"), all_versions = FALSE)) }
msg(length(pfm), "motifs (", source_m, ")")
peaks <- rownames(da$counts)
gr <- GRanges(sub(":.*", "", peaks), IRanges(as.integer(sub(".*:(\\d+)-.*", "\\1", peaks)) + 1, as.integer(sub(".*-", "", peaks))))
names(gr) <- peaks
ok <- as.character(seqnames(gr)) %in% names(Rsamtools::scanFaIndex(genome) |> (\(x) setNames(x, as.character(seqnames(x))))())
gr <- gr[ok]
seqs <- Biostrings::getSeq(genome, gr); gc <- Biostrings::letterFrequency(seqs, "GC", as.prob = TRUE)[, 1]
mm <- motifmatchr::matchMotifs(pfm, seqs, out = "matches"); hits <- as.matrix(motifmatchr::motifMatches(mm)); rownames(hits) <- names(gr)
motif_names <- unname(vapply(pfm, name, character(1))); names(motif_names) <- names(pfm)

find_motifs <- function(fg, n_bg = 40000) {
  fg <- intersect(fg, names(gr)); if (length(fg) < 50) return(NULL)
  bg_pool <- setdiff(names(gr), fg)
  # GC-matched background: sample from the pool with weights following the foreground GC distribution
  br <- cut(gc, breaks = seq(0, 1, 0.05), include.lowest = TRUE); fg_d <- table(br[names(gr) %in% fg]) / length(fg)
  w <- as.numeric(fg_d[br[match(bg_pool, names(gr))]]); w[is.na(w)] <- 0
  set.seed(SEED); bg <- sample(bg_pool, min(n_bg, sum(w > 0)), prob = w)
  fg_c <- colSums(hits[fg, , drop = FALSE]); bg_c <- colSums(hits[bg, , drop = FALSE])
  p <- phyper(fg_c - 1, bg_c, length(bg) - bg_c, length(fg), lower.tail = FALSE)
  data.frame(motif = names(fg_c), motif.name = motif_names[names(fg_c)], observed = fg_c, percent.observed = 100 * fg_c / length(fg),
             percent.background = 100 * bg_c / length(bg), fold.enrichment = (fg_c / length(fg)) / pmax(bg_c / length(bg), 1e-6),
             pvalue = p, p.adjust = p.adjust(p, "BH")) |> dplyr::arrange(pvalue)
}
res <- list()
for (key in names(da$results)) {
  r <- da$results[[key]]
  for (dir in c("up", "down")) {
    fg <- rownames(r)[!is.na(r$padj) & r$padj < ALPHA & (if (dir == "up") r$log2FoldChange > 0 else r$log2FoldChange < 0)]
    e <- find_motifs(fg); if (is.null(e)) { msg("skip", key, dir, "- <50 peaks"); next }
    res[[paste(key, dir)]] <- e; write_tsv(e, file.path(od, paste0("motifs_", key, "_", dir, ".tsv")))
    msg(key, dir, ":", sum(e$p.adjust < 0.05), "motifs at FDR<0.05 among", length(fg), "peaks")
    safe_plot({ top <- head(e, 20)
      save_plot(ggplot(top, aes(fold.enrichment, reorder(motif.name, fold.enrichment), fill = -log10(p.adjust))) + geom_col() + theme_bw() +
        labs(y = NULL, title = paste("Motifs in peaks", dir, "in", key)), file.path(od, paste0("motifs_", key, "_", dir, ".pdf")), w = 8, h = 7) })
    cat("HOMER alternative:  findMotifsGenome.pl", file.path(BATAC_OUT, "BA04_da", paste0("da_", key, "_", dir, ".bed")), fa, file.path(od, paste0("homer_", key, "_", dir)), "-size given -p 8\n")
  }
}
saveRDS(res, file.path(BATAC_DATA, "BA05_motifs.rds")); msg("wrote", file.path(BATAC_DATA, "BA05_motifs.rds"))
