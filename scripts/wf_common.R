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

read_samples <- function() {
  st <- read.delim(ev("SAMPLES_TSV"), stringsAsFactors = FALSE)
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
