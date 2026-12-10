# A03_atac_qc_merge.R — load each sample's cellranger-atac output, build a
# common peak set, QC each sample, merge. (Workshop Module 16.)
#
# In plain words:
#   The first ATAC R step. Each sample has its own peaks, so the step first
#   builds one shared set, counts every sample against it, computes the ATAC
#   quality metrics for each nucleus, removes poor nuclei and joins the samples
#   into one object.
#
# In:  ${COUNTS_ATAC}/<sample_id>/outs/{peaks.bed, fragments.tsv.gz, filtered_peak_bc_matrix.h5}
# Out: ${ATAC_DATA}/A03_merged_qc.rds, QC plots + qc_summary.tsv in ${ATAC_OUT}/A03_qc/

source("wf_common.R"); source("wf_atac.R")
od <- outdir("A03_qc")
st <- read_samples()
anno <- atac_annotation()

min_frags <- evn("ATAC_MIN_FRAGS", 1000); max_frags <- evn("ATAC_MAX_FRAGS", 0)
min_tss   <- evn("ATAC_MIN_TSS", 2);      max_nuc   <- evn("ATAC_MAX_NUC", 4)
min_frip  <- evn("ATAC_MIN_FRIP", 0.15)
test_mode <- evn("TEST_MODE", 0) == 1;    test_cells <- evn("TEST_CELLS", 500)
non_nuc   <- atac_non_nuclear()

outs <- function(sid) file.path(COUNTS, sid, "outs")

# ---- 1. common peak set: union of every sample's peaks ------------------------
# Peaks are called separately per sample, so they never line up exactly;
# reduce() merges overlapping peaks into one shared feature set.
peaks <- lapply(st$sample_id, function(sid) {
  p <- read.table(file.path(outs(sid), "peaks.bed"), comment.char = "#",
                  col.names = c("chr", "start", "end"))[, 1:3]
  makeGRangesFromDataFrame(p)
})
combined <- reduce(do.call(c, unname(peaks)))
w <- width(combined)
combined <- combined[w > 20 & w < 10000]
combined <- combined[!as.character(seqnames(combined)) %in% non_nuc]
msg(length(combined), "peaks in the combined peak set")

# ---- 2. per-sample objects on the shared peaks ----------------------------------
objs <- list(); qc_rows <- list()
for (i in seq_len(nrow(st))) {
  sid <- st$sample_id[i]; msg("loading", sid)
  cells <- colnames(Read10X_h5(file.path(outs(sid), "filtered_peak_bc_matrix.h5")))
  frag  <- CreateFragmentObject(file.path(outs(sid), "fragments.tsv.gz"), cells = cells)
  # total fragments per cell, for FRiP
  cf <- CountFragments(file.path(outs(sid), "fragments.tsv.gz"), cells = cells)
  counts <- FeatureMatrix(fragments = frag, features = combined, cells = cells)
  assay  <- CreateChromatinAssay(counts, fragments = frag, annotation = anno, sep = c("-", "-"))
  obj <- CreateSeuratObject(assay, assay = "peaks", project = sid)
  obj$sample <- sid; obj$condition <- st$condition[i]; obj$replicate <- st$replicate[i]
  obj$total_frags <- cf$frequency_count[match(colnames(obj), cf$CB)]
  obj$FRiP <- obj$nCount_peaks / obj$total_frags

  obj <- NucleosomeSignal(obj)
  obj <- TSSEnrichment(obj, fast = FALSE)

  # Deterministic names "<sample>_<barcode>" (same rule as the RNA track)
  obj <- RenameCells(obj, new.names = paste(sid, sub("-\\d+$", "", colnames(obj)), sep = "_"))

  n0 <- ncol(obj)
  keep <- obj$nCount_peaks >= min_frags & obj$TSS.enrichment >= min_tss &
          obj$nucleosome_signal <= max_nuc & obj$FRiP >= min_frip
  keep[is.na(keep)] <- FALSE
  if (max_frags > 0) keep <- keep & obj$nCount_peaks <= max_frags
  obj <- obj[, keep]
  if (test_mode && ncol(obj) > test_cells) {
    set.seed(SEED); obj <- obj[, sample(colnames(obj), test_cells)]
    msg("TEST_MODE: subsampled", sid, "to", test_cells, "cells")
  }
  qc_rows[[sid]] <- data.frame(sample = sid, cells_called = n0, cells_kept = ncol(obj),
    median_frags_in_peaks = median(obj$nCount_peaks), median_TSS = round(median(obj$TSS.enrichment), 2),
    median_nucleosome = round(median(obj$nucleosome_signal), 2), median_FRiP = round(median(obj$FRiP), 3))
  objs[[sid]] <- obj
}

merged <- if (length(objs) > 1) merge(objs[[1]], objs[-1]) else objs[[1]]

p1 <- VlnPlot(merged, c("nCount_peaks", "TSS.enrichment", "nucleosome_signal", "FRiP"),
              group.by = "sample", pt.size = 0, ncol = 4)
save_plot(p1, file.path(od, "qc_violin_by_sample.pdf"), w = 16, h = 5)
p2 <- ggplot(merged@meta.data, aes(nCount_peaks, TSS.enrichment, colour = FRiP)) +
  geom_point(size = 0.3) + scale_x_log10() + facet_wrap(~sample) + theme_bw()
save_plot(p2, file.path(od, "qc_frags_vs_tss_by_sample.pdf"), w = 12, h = 9)
safe_plot(save_plot(TSSPlot(merged, group.by = "sample") + NoLegend(),
                    file.path(od, "tss_profile_by_sample.pdf"), w = 10, h = 6))
safe_plot(save_plot(FragmentHistogram(merged, group.by = "sample"),
                    file.path(od, "fragment_length_by_sample.pdf"), w = 10, h = 6))

qc <- bind_rows(qc_rows)
write.table(qc, file.path(od, "qc_summary.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
print(qc)
saveRDS(merged, file.path(DATA, "A03_merged_qc.rds"))
msg("wrote", file.path(DATA, "A03_merged_qc.rds"))
