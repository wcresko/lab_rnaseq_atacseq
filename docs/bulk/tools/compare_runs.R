# tools/compare_runs.R - what differs between two finished runs?
# Usage:  Rscript tools/compare_runs.R <runA WORK dir> <runB WORK dir> [out.tsv]
#
# Reads each run's analysis/provenance/ (config_used.sh, pipeline_version.txt,
# pipeline_git_commit.txt) and the summary tables the steps write, then prints
# (1) every config variable whose value differs, (2) the headline numbers side
# by side: cells per sample after QC, doublets removed, clusters, cell types,
# DE genes per contrast, run report date. Answers "why does my rerun look
# different?" without opening either run. Needs only base R.
#
# Works for the ATAC track too: pass analysis/atac as the WORK dirs' subfolder
# is detected automatically when ${WORK}/analysis/atac/provenance exists.

args <- commandArgs(trailingOnly = TRUE)
if (any(args %in% c("--help", "-h")) || length(args) < 2) {
  cat(sub("^# ?", "", readLines(sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)), n = 12)), sep = "\n"); quit(status = 0)
}
a <- args[1]; b <- args[2]; out <- if (length(args) >= 3) args[3] else ""

read_config <- function(work) {
  f <- file.path(work, "analysis", "provenance", "config_used.sh")
  if (!file.exists(f)) f <- file.path(work, "analysis", "atac", "provenance", "config_used.sh")
  if (!file.exists(f)) { message("no provenance/config_used.sh under ", work); return(character()) }
  l <- grep("^export [A-Z_0-9]+=", readLines(f, warn = FALSE), value = TRUE)
  l <- sub("^export ", "", l); l <- sub("\\s+#.*$", "", l)       # drop trailing comments
  k <- sub("=.*$", "", l); v <- sub("^[^=]*=", "", l)
  v <- gsub('^"|"$', "", v)
  setNames(v, k)
}
read_one <- function(work, path) {
  f <- file.path(work, path)
  if (file.exists(f)) trimws(readLines(f, n = 1, warn = FALSE)) else NA_character_
}
read_tsv <- function(work, path) {
  f <- file.path(work, path)
  if (file.exists(f)) read.delim(f, stringsAsFactors = FALSE, check.names = FALSE) else NULL
}
num <- function(work, path, fun) { t <- read_tsv(work, path); if (is.null(t)) NA else tryCatch(fun(t), error = function(e) NA) }

cat("==== runs ====\n")
cat(sprintf("A: %s\n   pipeline %s  commit %s\n", a, read_one(a, "analysis/provenance/pipeline_version.txt"), read_one(a, "analysis/provenance/pipeline_git_commit.txt")))
cat(sprintf("B: %s\n   pipeline %s  commit %s\n", b, read_one(b, "analysis/provenance/pipeline_version.txt"), read_one(b, "analysis/provenance/pipeline_git_commit.txt")))

# ---- 1. config differences --------------------------------------------------
ca <- read_config(a); cb <- read_config(b)
keys <- union(names(ca), names(cb))
# ignore the run-specific paths: they always differ
keys <- setdiff(keys, c("WORK", "WF", "COUNTS", "ANALYSIS", "DATA", "OUT", "LOGS", "COUNTS_ATAC", "ATAC_DATA", "ATAC_OUT", "SB_OPTS", "FASTQ_DIR", "ATAC_FASTQ_DIR"))
diffs <- data.frame(variable = keys, A = ca[keys], B = cb[keys], stringsAsFactors = FALSE)
diffs[is.na(diffs)] <- "(unset)"
diffs <- diffs[diffs$A != diffs$B, ]
cat("\n==== config variables that differ (", nrow(diffs), ") ====\n", sep = "")
if (nrow(diffs)) print(diffs, row.names = FALSE, right = FALSE) else cat("none\n")

# ---- 2. headline numbers ------------------------------------------------------
sum_qc <- function(w) { t <- read_tsv(w, "analysis/output/03_qc/qc_summary.tsv"); if (is.null(t)) return(c(samples = NA, cells_after_qc = NA))
  c(samples = nrow(t), cells_after_qc = if ("cells_kept" %in% names(t)) sum(t$cells_kept) else NA) }
n_rows  <- function(w, p) num(w, p, nrow)
de_genes <- function(w) num(w, "analysis/output/07_de/de_summary.tsv", function(t) sum(if ("n_sig" %in% names(t)) t$n_sig else t$n_sig_padj05, na.rm = TRUE))
hl <- rbind(
  data.frame(metric = c("samples", "cells_after_qc"), A = sum_qc(a), B = sum_qc(b)),
  data.frame(metric = "doublets_removed", A = num(a, "analysis/output/04_doublets/doublet_summary.tsv", function(t) sum(t[[grep("doublet", names(t))[1]]])),
             B = num(b, "analysis/output/04_doublets/doublet_summary.tsv", function(t) sum(t[[grep("doublet", names(t))[1]]]))),
  data.frame(metric = "clusters", A = n_rows(a, "analysis/output/05_cluster/cluster_by_sample_counts.tsv"), B = n_rows(b, "analysis/output/05_cluster/cluster_by_sample_counts.tsv")),
  data.frame(metric = "cell_types", A = num(a, "analysis/output/06_markers/annotation_log_prefilled.tsv", function(t) length(unique(t[[grep("celltype|cell_type", names(t))[1]]]))),
             B = num(b, "analysis/output/06_markers/annotation_log_prefilled.tsv", function(t) length(unique(t[[grep("celltype|cell_type", names(t))[1]]])))),
  data.frame(metric = "DE_genes_significant_all_contrasts", A = de_genes(a), B = de_genes(b)),
  data.frame(metric = "report_rendered", A = !is.na(read_one(a, "analysis/run_report.html")), B = !is.na(read_one(b, "analysis/run_report.html")))
)
cat("\n==== headline numbers ====\n"); print(hl, row.names = FALSE, right = FALSE)

if (nzchar(out)) {
  res <- rbind(data.frame(kind = "config", variable = diffs$variable, A = diffs$A, B = diffs$B),
               data.frame(kind = "metric", variable = hl$metric, A = as.character(hl$A), B = as.character(hl$B)))
  write.table(res, out, sep = "\t", quote = FALSE, row.names = FALSE); cat("\nwrote", out, "\n")
}
