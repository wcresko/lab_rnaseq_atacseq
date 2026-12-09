# wf_atac.R — shared setup for the scATAC steps, sourced AFTER wf_common.R.
# Non-model species: gene annotation comes from the GTF and sequence from the
# genome FASTA, so no BSgenome / EnsDb package is needed.
#
# In plain words:
#   Sourced by the ATAC steps after wf_common.R. It builds the gene annotation
#   Signac needs from the GTF and opens the genome FASTA, so no species-specific
#   R package is required.
#

suppressPackageStartupMessages({
  library(Signac); library(GenomicRanges); library(rtracklayer); library(Rsamtools)
})

# Gene annotation in the form Signac expects (gene_name, gene_id, gene_biotype,
# tx_id, type), built from GENOME_GTF. Missing gene_name falls back to gene_id
# (the same rule Cell Ranger uses, so names match the RNA track); missing
# gene_biotype is treated as protein_coding so TSS enrichment has genes to use.
atac_annotation <- function(gtf = ev("GENOME_GTF")) {
  gr <- rtracklayer::import(gtf)
  gr <- gr[gr$type %in% c("exon", "CDS", "UTR", "five_prime_utr",
                          "three_prime_utr", "gene", "transcript")]
  if (is.null(gr$gene_name)) gr$gene_name <- NA_character_
  gr$gene_name <- ifelse(is.na(gr$gene_name) | gr$gene_name == "", gr$gene_id, gr$gene_name)
  if (is.null(gr$gene_biotype)) gr$gene_biotype <- "protein_coding"
  gr$gene_biotype[is.na(gr$gene_biotype)] <- "protein_coding"
  gr$tx_id <- if (is.null(gr$transcript_id)) gr$gene_id else gr$transcript_id
  gr <- gr[!is.na(gr$tx_id)]
  mcols(gr) <- mcols(gr)[, c("gene_name", "gene_id", "gene_biotype", "tx_id", "type")]
  gr
}

# Indexed FASTA handle for motif and GC work (creates the .fai if missing).
atac_genome <- function(fa = ev("GENOME_FASTA")) {
  if (!file.exists(paste0(fa, ".fai"))) Rsamtools::indexFa(fa)
  Rsamtools::FaFile(fa)
}

# Non-nuclear contigs (mito) from config, as a character vector.
atac_non_nuclear <- function() {
  x <- ev("ATAC_NON_NUCLEAR"); if (!nzchar(x)) character(0) else strsplit(x, ",")[[1]]
}

# Run a plotting expression; if it fails (e.g. a plot needs data that a
# small test run lacks), log and continue instead of killing the job.
safe_plot <- function(expr) tryCatch(expr, error = function(e)
  msg("plot skipped:", conditionMessage(e)))
