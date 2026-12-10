# BA04_bulk_atac_da.R - differential accessibility between conditions in bulk
# ATAC-seq, with the same design (DE_DESIGN / DE_FACTOR / DE_CONTRASTS) and the
# same engine (run_de: DESeq2 | edgeR | limma) as every other DE in the pipeline.
#
# In plain words:
#   Takes the peaks x samples count table from BA03 and asks, peak by peak,
#   whether accessibility differs between the conditions. Also writes a sample
#   PCA (do replicates group?), the peaks annotated with their nearest gene, and
#   a BED per contrast for a genome browser. The gene-level summary lets the
#   bulk ATAC result be read next to the bulk / pseudobulk RNA results.
#
# In:  ${COUNTS_BATAC}/peaks/counts_peaks.tsv, samples_bulk_atac.tsv, GENOME_GTF
# Out: ${BATAC_DATA}/BA04_da.rds, ${BATAC_OUT}/BA04_da/ (da_<alt>_vs_<ref>.tsv,
#      da_summary.tsv, pca_samples.pdf, peaks_annotated.tsv, da_<contrast>_up/down.bed,
#      fragment_sizes.pdf, tss_profiles.pdf)

source("wf_common.R")
COUNTS_BATAC <- ev("COUNTS_BATAC", file.path(WORK, "counts_bulk_atac"))
BATAC_DATA <- ev("BATAC_DATA", file.path(WORK, "analysis", "bulk_atac", "data"))
BATAC_OUT  <- ev("BATAC_OUT",  file.path(WORK, "analysis", "bulk_atac", "output"))
dir.create(BATAC_DATA, recursive = TRUE, showWarnings = FALSE)
od <- file.path(BATAC_OUT, "BA04_da"); dir.create(od, recursive = TRUE, showWarnings = FALSE)
st <- read_samples(ev("BATAC_SAMPLES_TSV"))
counts <- as.matrix(read.delim(file.path(COUNTS_BATAC, "peaks", "counts_peaks.tsv"), row.names = 1, check.names = FALSE))
counts <- counts[, st$sample_id, drop = FALSE]
msg(nrow(counts), "peaks x", ncol(counts), "samples")

# ---- QC table: BA02 numbers + FRiP from BA03, flagged against ENCODE-style thresholds ----
safe_plot({
  qc <- bind_rows(lapply(st$sample_id, function(s) { f <- file.path(COUNTS_BATAC, s, "qc.tsv"); if (file.exists(f)) read.delim(f) }))
  fr <- file.path(COUNTS_BATAC, "peaks", "frip.tsv")
  if (file.exists(fr)) qc <- merge(qc, read.delim(fr)[, c("sample_id", "frip")], by = "sample_id", all.x = TRUE)
  thr <- list(tss_enrichment = c(">=", evn("BATAC_MIN_TSS", 5)), frac_mito = c("<=", evn("BATAC_MAX_MITO", 0.3)), dup_rate = c("<=", evn("BATAC_MAX_DUP", 0.3)),
              NRF = c(">=", evn("BATAC_MIN_NRF", 0.7)), PBC1 = c(">=", evn("BATAC_MIN_PBC1", 0.7)), PBC2 = c(">=", evn("BATAC_MIN_PBC2", 1)), frip = c(">=", evn("BATAC_MIN_FRIP", 0.2)))
  flags <- character(nrow(qc))
  for (m in names(thr)) if (m %in% names(qc)) {
    v <- suppressWarnings(as.numeric(qc[[m]])); lim <- as.numeric(thr[[m]][2])
    bad <- !is.na(v) & (if (thr[[m]][1] == ">=") v < lim else v > lim)
    flags[bad] <- paste(flags[bad], sprintf("%s=%s(%s%s)", m, format(v[bad]), thr[[m]][1], lim))
  }
  qc$flags <- trimws(flags)
  qd <- file.path(BATAC_OUT, "BA02_qc"); dir.create(qd, recursive = TRUE, showWarnings = FALSE)
  write_tsv(qc, file.path(qd, "qc_all_samples.tsv"))
  if (any(nzchar(qc$flags))) cat("\n!!!! ATAC QC WARNING:", sum(nzchar(qc$flags)), "sample(s) fail a threshold (BATAC_MIN_TSS/NRF/PBC1/PBC2/FRIP, BATAC_MAX_MITO/DUP):\n",
                                paste0("     ", qc$sample_id[nzchar(qc$flags)], ": ", qc$flags[nzchar(qc$flags)], collapse = "\n"), "\n\n")
  else msg("ATAC QC: all", nrow(qc), "samples pass the ENCODE-style thresholds")
})

# ---- QC plots from BA02 ------------------------------------------------------
safe_plot({
  fs <- bind_rows(lapply(st$sample_id, function(s) { f <- file.path(COUNTS_BATAC, s, "fragment_sizes.txt")
    if (file.exists(f)) cbind(sample = s, read.delim(f, header = FALSE, col.names = c("size", "n"))) }))
  if (nrow(fs)) save_plot(ggplot(fs, aes(size, n, colour = sample)) + geom_line() + theme_bw() + scale_y_log10() +
    labs(title = "Fragment-size distribution (expect nucleosome-free <100 bp and ~200 bp mono-nucleosome peaks)"),
    file.path(od, "fragment_sizes.pdf"), w = 9, h = 5)
  tp <- bind_rows(lapply(st$sample_id, function(s) { f <- file.path(COUNTS_BATAC, s, "tss_profile.txt")
    if (file.exists(f)) cbind(sample = s, read.delim(f, header = FALSE, col.names = c("pos", "n"))) }))
  if (nrow(tp)) save_plot(ggplot(tp, aes(pos, n, colour = sample)) + geom_line() + theme_bw() +
    labs(x = "distance from TSS (bp)", title = "Cut sites around TSSs"), file.path(od, "tss_profiles.pdf"), w = 8, h = 5)
})

# ---- nearest gene per peak (from the GTF) --------------------------------------
annot <- NULL
safe_plot({
  suppressPackageStartupMessages({ library(GenomicRanges); library(rtracklayer) })
  gtf <- rtracklayer::import(ev("GENOME_GTF")); genes <- gtf[gtf$type == "gene"]
  if (!length(genes)) genes <- gtf[gtf$type == "transcript"]
  gname <- if ("gene_name" %in% names(mcols(genes))) ifelse(is.na(genes$gene_name), genes$gene_id, genes$gene_name) else genes$gene_id
  pk <- GRanges(sub(":.*", "", rownames(counts)), IRanges(as.integer(sub(".*:(\\d+)-.*", "\\1", rownames(counts))) + 1, as.integer(sub(".*-", "", rownames(counts)))))
  tss <- resize(genes, 1, fix = "start")
  d <- distanceToNearest(pk, tss, ignore.strand = TRUE)
  annot <- data.frame(peak = rownames(counts), nearest_gene = NA, distance_to_tss = NA)
  annot$nearest_gene[queryHits(d)] <- gname[subjectHits(d)]; annot$distance_to_tss[queryHits(d)] <- mcols(d)$distance
  annot$class <- ifelse(is.na(annot$distance_to_tss), "unannotated", ifelse(annot$distance_to_tss <= 1000, "promoter", ifelse(annot$distance_to_tss <= 50000, "proximal", "distal")))
  write_tsv(annot, file.path(od, "peaks_annotated.tsv"))
  print(table(annot$class))
})

# ---- design and test ------------------------------------------------------------
ds <- design_spec(st); f <- ds$factor; coldata <- ds$coldata[colnames(counts), , drop = FALSE]
design_ok <- check_design(coldata, f, min_reps = 2, label = "BA04")
batch_cols <- check_batches(coldata, f)
de <- run_de(counts, coldata, ds$formula, f, if (design_ok) ds$contrasts else list(), min_counts = 10,
             interactions = if (design_ok) ds$interactions else list())
msg("engine:", de$method)
write_de_extras(de, od, prefix = "da_", feature = "peak")
ordination_permanova(counts, coldata, de$design, od, colour = f)
safe_plot({
  v <- de$vst[order(apply(de$vst, 1, var), decreasing = TRUE)[1:min(5000, nrow(de$vst))], ]
  pc <- prcomp(t(v)); pd <- data.frame(pc$x[, 1:2], coldata[rownames(pc$x), , drop = FALSE]); ve <- round(100 * pc$sdev^2 / sum(pc$sdev^2), 1)
  save_plot(ggplot(pd, aes(PC1, PC2, colour = .data[[f]], label = sample_id)) + geom_point(size = 3) + geom_text(vjust = -1, size = 3) + theme_bw() +
              labs(x = paste0("PC1 (", ve[1], "%)"), y = paste0("PC2 (", ve[2], "%)"), title = "Bulk ATAC sample PCA (top 5000 variable peaks)"),
            file.path(od, "pca_samples.pdf"), w = 7, h = 6)
})
for (key in names(de$results)) {
  r <- de$results[[key]]; r <- cbind(peak = rownames(r), r)
  if (!is.null(annot)) r <- cbind(r, annot[match(r$peak, annot$peak), c("nearest_gene", "distance_to_tss", "class")])
  write.table(r, file.path(od, paste0("da_", key, ".tsv")), sep = "\t", quote = FALSE, row.names = FALSE)
  sig <- r[!is.na(r$padj) & r$padj < ALPHA, ]
  bed <- function(x, fn) if (nrow(x)) writeLines(paste(sub(":.*", "", x$peak), sub(".*:(\\d+)-.*", "\\1", x$peak), sub(".*-", "", x$peak), x$peak, round(x$log2FoldChange, 2), sep = "\t"), fn)
  bed(sig[sig$log2FoldChange > 0, ], file.path(od, paste0("da_", key, "_up.bed"))); bed(sig[sig$log2FoldChange < 0, ], file.path(od, paste0("da_", key, "_down.bed")))
  msg(key, ":", nrow(sig), "peaks at padj <", ALPHA, "(", sum(sig$log2FoldChange > 0), "more open in", sub("_vs_.*", "", key), ")")
  if (!is.null(annot) && nrow(sig)) write_tsv(sig |> dplyr::filter(!is.na(nearest_gene)) |> dplyr::group_by(nearest_gene) |>
    dplyr::summarise(n_peaks = dplyr::n(), n_up = sum(log2FoldChange > 0), n_down = sum(log2FoldChange < 0), min_padj = min(padj)) |> dplyr::arrange(min_padj),
    file.path(od, paste0("da_", key, "_by_gene.tsv")))
}
if (length(de$results)) write_tsv(data.frame(contrast = names(de$results), alpha = ALPHA, n_sig = vapply(de$results, function(r) sum(r$padj < ALPHA, na.rm = TRUE), integer(1))),
                                  file.path(od, "da_summary.tsv")) else msg("DA skipped: not enough replicates per level")
saveRDS(list(results = de$results, interactions = de$interactions, vst = de$vst, counts = counts, coldata = coldata, annot = annot, method = de$method,
             alpha = ALPHA, design = ds[c("formula", "factor", "ref", "levels", "contrasts", "interactions")]), file.path(BATAC_DATA, "BA04_da.rds"))
msg("wrote", file.path(BATAC_DATA, "BA04_da.rds"))
