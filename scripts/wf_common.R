# wf_common.R — shared setup sourced by every step script.
# All run-specific values come from config/config.sh via environment variables.
#
# In plain words:
#   Every R step starts by sourcing this file. It reads the settings from
#   config.sh, sets the folder paths, and provides the small helpers (logging,
#   tables, plots, experimental design checks) so the step scripts stay short.
#

# `Rscript NN_step.R --help` prints the script's header comment (purpose, inputs,
# outputs, config variables) and exits, without loading packages or data.
local({
  a <- commandArgs(trailingOnly = FALSE)
  if (any(a %in% c("--help", "-h"))) {
    f <- sub("^--file=", "", grep("^--file=", a, value = TRUE))
    if (length(f) == 1 && file.exists(f)) {
      l <- readLines(f, warn = FALSE)
      n <- which(!grepl("^#", l))[1]
      hdr <- if (is.na(n)) l else l[seq_len(n - 1)]
      cat(sub("^# ?", "", hdr), sep = "\n")
    }
    cat("\nConfig: config/config.sh  |  Docs: Config.qmd, Steps.qmd, guides/<step>.qmd\n")
    quit(save = "no", status = 0)
  }
})

suppressPackageStartupMessages({
  library(Seurat); library(dplyr); library(ggplot2); library(patchwork)
})

ev <- function(name, default = "") {
  v <- Sys.getenv(name, unset = default); if (v == "") default else v
}
evn <- function(name, default) as.numeric(ev(name, as.character(default)))

WORK   <- ev("WORK");  stopifnot(nzchar(WORK))
COUNTS <- ev("COUNTS", file.path(WORK, "counts"))
DATA   <- ev("DATA",   file.path(WORK, "analysis", "data"))
OUT    <- ev("OUT",    file.path(WORK, "analysis", "output"))
dir.create(DATA, recursive = TRUE, showWarnings = FALSE)
dir.create(OUT,  recursive = TRUE, showWarnings = FALSE)

# Pipeline version (VERSION file at the repo root), written into provenance
# and the run report so a methods section can cite it.
PIPELINE_VERSION <- local({
  vf <- file.path(ev("WF", dirname(getwd())), "VERSION")
  if (!file.exists(vf)) vf <- file.path(dirname(getwd()), "VERSION")
  if (file.exists(vf)) trimws(readLines(vf, n = 1, warn = FALSE)) else "unknown"
})

read_samples <- function(path = ev("SAMPLES_TSV")) {
  st <- read.delim(path, stringsAsFactors = FALSE)
  st[] <- lapply(st, function(x) if (is.character(x)) sub("\r$", "", x) else x)  # Excel CRLF
  stopifnot(all(c("sample_id", "fastq_sample", "condition", "replicate") %in% names(st)))
  st
}

outdir <- function(step) {
  d <- file.path(OUT, step); dir.create(d, recursive = TRUE, showWarnings = FALSE); d
}

msg <- function(...) cat("====", ..., "====\n")

write_tsv <- function(x, path, rownames_as = NULL) {
  if (!is.null(rownames_as)) x <- cbind(setNames(data.frame(rownames(x)), rownames_as), x)
  write.table(x, path, sep = "\t", quote = FALSE, row.names = FALSE)
  msg("wrote", path)
}

save_plot <- function(p, path, w = 10, h = 7) {
  ggsave(path, plot = p, width = w, height = h, limitsize = FALSE)
  # png twin for the run report (report.qmd embeds pngs)
  ggsave(sub("\\.pdf$", ".png", path), plot = p, width = w, height = h,
         dpi = 150, limitsize = FALSE)
  msg("wrote", path)
}

# Run a plotting (or other optional) expression; if it fails, log and continue
# instead of killing the job. Used for plots that need data a small test run lacks.
safe_plot <- function(expr) tryCatch(expr, error = function(e)
  msg("plot skipped:", conditionMessage(e)))

# Optional add-on: TRUE when the named package can be loaded, else a log line.
has_pkg <- function(pkg) {
  ok <- suppressWarnings(requireNamespace(pkg, quietly = TRUE))
  if (!ok) msg("optional package", pkg, "not installed - skipping that part")
  ok
}

# ---- experimental design helpers (used by 07, 08, A07) -------------------------
# DE_DESIGN     formula string, default "~ condition". Extra terms must be columns
#               of samples.tsv (e.g. "~ batch + condition", "~ pair + condition").
# DE_FACTOR     the factor being tested, default "condition".
# DE_REFERENCE  reference level of DE_FACTOR (default: alphabetically first).
# DE_CONTRASTS  optional, ";"-separated "alt_vs_ref" pairs; default = every other
#               level vs the reference.
design_spec <- function(st) {
  f   <- ev("DE_FACTOR", "condition")
  fml <- ev("DE_DESIGN", paste("~", f))
  ref <- ev("DE_REFERENCE")
  coldata <- st[!duplicated(st$sample_id), setdiff(names(st), "fastq_sample"), drop = FALSE]
  rownames(coldata) <- coldata$sample_id
  if (!f %in% names(coldata)) stop("DE_FACTOR '", f, "' is not a column of samples.tsv")
  lv <- sort(unique(as.character(coldata[[f]])))
  if (nzchar(ref)) {
    if (!ref %in% lv) stop("DE_REFERENCE '", ref, "' is not a level of ", f)
    lv <- c(ref, setdiff(lv, ref))
  }
  coldata[[f]] <- factor(coldata[[f]], levels = lv)
  terms <- all.vars(as.formula(fml))
  missing <- setdiff(terms, names(coldata))
  if (length(missing)) stop("DE_DESIGN uses columns missing from samples.tsv: ",
                            paste(missing, collapse = ", "))
  for (tm in setdiff(terms, f))
    if (is.character(coldata[[tm]])) coldata[[tm]] <- factor(coldata[[tm]])
  cs <- ev("DE_CONTRASTS")
  contrasts <- if (nzchar(cs)) {
    lapply(strsplit(cs, ";")[[1]], function(x) {
      p <- strsplit(trimws(x), "_vs_")[[1]]
      if (length(p) != 2 || !all(p %in% lv))
        stop("bad DE_CONTRASTS entry '", x, "' (use alt_vs_ref with levels of ", f, ")")
      p })
  } else lapply(lv[-1], function(a) c(a, lv[1]))
  msg("design:", fml, "| factor:", f, "| reference:", lv[1],
      "| contrasts:", paste(sapply(contrasts, function(p) paste(p, collapse = "_vs_")), collapse = ", "))
  list(formula = as.formula(fml), factor = f, ref = lv[1], levels = lv,
       coldata = coldata, contrasts = contrasts)
}

# Replicates per level of the tested factor. Prints a loud warning below 3
# (pseudobulk and abundance tests with 2 replicates per group have very little
# power) and returns FALSE when any level has fewer than `min_reps` samples.
check_design <- function(coldata, factor_name, min_reps = 2, label = "") {
  tab <- table(coldata[[factor_name]])
  msg(label, "samples per", factor_name, ":",
      paste(names(tab), tab, sep = "=", collapse = ", "))
  if (any(tab < 3)) cat(
    "\n!!!! DESIGN WARNING: fewer than 3 replicates in",
    paste(names(tab)[tab < 3], collapse = ", "), "!!!!\n",
    "!!!! Tests with 2 replicates per group detect only large, consistent effects.\n",
    "!!!! Treat results as preliminary. See the Experimental design page (learn/design).\n\n")
  length(tab) >= 2 && all(tab >= min_reps)
}

# Ortholog table (tools/make_ortholog_table.R): gene, human, zebrafish, fly, ...
# Returns NULL (with a message) when ORTHOLOG_TABLE is unset or missing.
read_orthologs <- function() {
  f <- ev("ORTHOLOG_TABLE")
  if (!nzchar(f) || !file.exists(f)) { msg("ORTHOLOG_TABLE not set/found - ortholog-based steps skipped"); return(NULL) }
  o <- read.delim(f, stringsAsFactors = FALSE)
  stopifnot("gene" %in% names(o))
  o
}

# ---- differential testing engine (07, B04): DE_METHOD = deseq2 | edger | limma ------
# One interface, three engines, the same output columns (baseMean, log2FoldChange,
# pvalue, padj, stat; log2FoldChange_shrunk for DESeq2 when LFC_SHRINK=1), so the
# enrichment step and the report read any of them. `counts` = genes x samples
# (integer), `coldata` rows in the same order, `design` a formula, `contrasts` a
# list of c(alt, ref) over `factor_name`. Returns list(results = named list of
# data.frames keyed "alt_vs_ref", vst = variance-stabilised matrix, fit = engine object).
run_de <- function(counts, coldata, design, factor_name, contrasts,
                   method = tolower(ev("DE_METHOD", "deseq2")), min_counts = 10,
                   shrink = evn("LFC_SHRINK", 1) == 1) {
  counts <- round(as.matrix(counts)); counts <- counts[rowSums(counts) >= min_counts, , drop = FALSE]
  res <- list()
  if (method == "deseq2") {
    suppressPackageStartupMessages(library(DESeq2))
    dds <- DESeqDataSetFromMatrix(counts, coldata, design = design)
    dds <- DESeq(dds, quiet = TRUE)
    vst_m <- tryCatch(assay(vst(dds, blind = TRUE)), error = function(e) log2(counts(dds, normalized = TRUE) + 1))
    do_shrink <- shrink && has_pkg("apeglm")
    for (con in contrasts) {
      alt <- con[1]; ref <- con[2]
      r <- results(dds, contrast = c(factor_name, alt, ref))
      if (do_shrink) safe_plot({
        coefn <- paste0(factor_name, "_", alt, "_vs_", ref)
        d2 <- dds
        if (!coefn %in% resultsNames(d2)) { d2[[factor_name]] <- relevel(d2[[factor_name]], ref = ref); d2 <- nbinomWaldTest(d2, quiet = TRUE) }
        sh <- lfcShrink(d2, coef = coefn, type = "apeglm", quiet = TRUE)
        r$log2FoldChange_shrunk <- sh$log2FoldChange[match(rownames(r), rownames(sh))]
      })
      res[[paste0(alt, "_vs_", ref)]] <- as.data.frame(r[order(r$padj), ])
    }
    return(list(results = res, vst = vst_m, fit = dds, method = "deseq2"))
  }
  if (method == "edger") {
    suppressPackageStartupMessages(library(edgeR))
    y <- DGEList(counts, samples = coldata); y <- calcNormFactors(y)
    mm <- model.matrix(design, data = coldata); y <- estimateDisp(y, mm)
    fit <- glmQLFit(y, mm)
    cpm_m <- edgeR::cpm(y, log = TRUE, prior.count = 2)
    for (con in contrasts) {
      alt <- con[1]; ref <- con[2]
      cd2 <- coldata; cd2[[factor_name]] <- relevel(factor(cd2[[factor_name]]), ref = ref)
      mm2 <- model.matrix(design, data = cd2); y2 <- estimateDisp(DGEList(counts, samples = cd2) |> calcNormFactors(), mm2)
      f2 <- glmQLFit(y2, mm2); coefn <- paste0(factor_name, alt)
      t <- glmQLFTest(f2, coef = coefn); tt <- topTags(t, n = Inf)$table
      r <- data.frame(baseMean = 2^tt$logCPM, log2FoldChange = tt$logFC, stat = tt$F * sign(tt$logFC),
                      pvalue = tt$PValue, padj = tt$FDR, row.names = rownames(tt))
      res[[paste0(alt, "_vs_", ref)]] <- r[order(r$padj), ]
    }
    return(list(results = res, vst = cpm_m, fit = fit, method = "edger"))
  }
  if (method == "limma") {
    suppressPackageStartupMessages({ library(edgeR); library(limma) })
    y <- calcNormFactors(DGEList(counts, samples = coldata))
    for (con in contrasts) {
      alt <- con[1]; ref <- con[2]
      cd2 <- coldata; cd2[[factor_name]] <- relevel(factor(cd2[[factor_name]]), ref = ref)
      mm2 <- model.matrix(design, data = cd2); v <- voom(y, mm2); fit <- eBayes(lmFit(v, mm2))
      tt <- topTable(fit, coef = paste0(factor_name, alt), n = Inf, sort.by = "none")
      r <- data.frame(baseMean = 2^tt$AveExpr, log2FoldChange = tt$logFC, stat = tt$t,
                      pvalue = tt$P.Value, padj = tt$adj.P.Val, row.names = rownames(tt))
      res[[paste0(alt, "_vs_", ref)]] <- r[order(r$padj), ]
    }
    v <- voom(y, model.matrix(design, data = coldata))
    return(list(results = res, vst = v$E, fit = fit, method = "limma"))
  }
  stop("DE_METHOD must be deseq2, edger or limma (got '", method, "')")
}

# Metadata column used to split an atlas by species (cross-species tools, 17,
# WGCNA_BY, CYTOTRACE_BY): NULL when the object has no such column.
species_col <- function(obj, col = ev("CROSS_SPECIES_COL", "species")) {
  if (col %in% colnames(obj@meta.data) && length(unique(obj@meta.data[[col]])) > 1) col else NULL
}
