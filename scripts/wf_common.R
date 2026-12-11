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

# WF_NO_SEURAT=1 (tests/run_tests.R on a machine without Seurat) loads only the helpers' own packages
suppressPackageStartupMessages({
  if (!nzchar(Sys.getenv("WF_NO_SEURAT"))) library(Seurat)
  library(dplyr); library(ggplot2); if (!nzchar(Sys.getenv("WF_NO_SEURAT")) || requireNamespace("patchwork", quietly = TRUE)) library(patchwork)
})

ev <- function(name, default = "") {
  v <- Sys.getenv(name, unset = default); if (v == "") default else v
}
evn <- function(name, default) as.numeric(ev(name, as.character(default)))

# One seed for every step (SEED in config.sh): UMAP, clustering, doublets,
# downsampling and permutations give the same answer on a rerun. Scripts call
# set.seed(SEED) again before any sampling so that order of execution does not matter.
SEED <- as.integer(evn("SEED", 20260101)); set.seed(SEED)
# FDR threshold behind every "n significant" count and every enrichment input (DE_ALPHA).
ALPHA <- evn("DE_ALPHA", 0.05)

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
      x <- trimws(x)
      # "alt_vs_ref@column=level" tests the contrast within one level of another column
      within <- NULL
      if (grepl("@", x, fixed = TRUE)) {
        w <- strsplit(sub("^[^@]*@", "", x), "=", fixed = TRUE)[[1]]
        if (length(w) != 2 || !w[1] %in% names(coldata) || !w[2] %in% as.character(coldata[[w[1]]]))
          stop("bad DE_CONTRASTS entry '", x, "' (use alt_vs_ref@column=level with a column and level of the sample sheet)")
        within <- w; x <- sub("@.*$", "", x)
      }
      p <- strsplit(x, "_vs_")[[1]]
      if (length(p) != 2 || !all(p %in% lv))
        stop("bad DE_CONTRASTS entry '", x, "' (use alt_vs_ref with levels of ", f, ")")
      attr(p, "within") <- within
      p })
  } else lapply(lv[-1], function(a) c(a, lv[1]))
  # DE_INTERACTIONS = "colA:colB;..." : every column must exist and be a factor
  ints <- ev("DE_INTERACTIONS")
  interactions <- if (nzchar(ints)) lapply(strsplit(ints, ";")[[1]], function(x) {
    p <- trimws(strsplit(x, ":", fixed = TRUE)[[1]])
    if (length(p) != 2 || !all(p %in% names(coldata))) stop("bad DE_INTERACTIONS entry '", x, "' (use colA:colB, columns of the sample sheet)")
    for (q in p) if (!is.factor(coldata[[q]])) coldata[[q]] <<- factor(coldata[[q]])
    p }) else list()
  msg("design:", fml, "| factor:", f, "| reference:", lv[1],
      "| contrasts:", paste(sapply(contrasts, function(p) {
        w <- attr(p, "within"); paste0(paste(p, collapse = "_vs_"), if (!is.null(w)) paste0("@", w[1], "=", w[2]) else "") }), collapse = ", "),
      if (length(interactions)) paste("| interactions:", paste(sapply(interactions, paste, collapse = ":"), collapse = ", ")) else "")
  list(formula = as.formula(fml), factor = f, ref = lv[1], levels = lv,
       coldata = coldata, contrasts = contrasts, interactions = interactions)
}

# Warn when a level of the tested factor sits entirely in one prep or sequencing
# batch (prep_batch / seq_batch columns of the sample sheet): the batch and the
# effect cannot be told apart. Returns the names of the confounded batch columns.
check_batches <- function(coldata, factor_name, cols = c("prep_batch", "seq_batch", "batch")) {
  bad <- character(0)
  for (b in intersect(cols, names(coldata))) {
    tab <- table(coldata[[factor_name]], coldata[[b]])
    if (nrow(tab) > 1 && ncol(tab) > 1 && any(rowSums(tab > 0) == 1) && !all(rowSums(tab > 0) == 1 & apply(tab > 0, 1, which) == apply(tab > 0, 1, which)[1])) {
      one <- rownames(tab)[rowSums(tab > 0) == 1]
      cat("\n!!!! BATCH WARNING: level(s)", paste(one, collapse = ", "), "of", factor_name,
          "come from a single", b, "- that batch and the effect cannot be separated.\n",
          "!!!! Balance factor levels across batches next time (learn/design#batches).\n\n")
      bad <- c(bad, b)
    }
  }
  bad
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

# ---- differential testing engine (07, B04, BA04): DE_METHOD = deseq2 | edger | limma ---
# One interface, three engines, the same output columns (baseMean, log2FoldChange,
# pvalue, padj, stat; log2FoldChange_shrunk for DESeq2 when LFC_SHRINK=1), so the
# enrichment step and the report read any of them. `counts` = genes x samples
# (integer), `coldata` rows in the same order, `design` a formula, `contrasts` a
# list of c(alt, ref) over `factor_name` (an attr "within" = c(column, level) tests
# the contrast inside that level only). Returns list(results = named list of
# data.frames keyed "alt_vs_ref" (or "alt_vs_ref@col=level"), interactions = list
# keyed by coefficient, interaction_residuals = list of data.frames, vst =
# variance-stabilised matrix, fit = engine object, filter = what the gene filter
# kept, sv = surrogate variables or NULL, block = the DE_BLOCK column or NULL).
#
# Options read from config.sh:
#   DE_FILTER  cpm (default: CPM >= DE_MIN_CPM in >= DE_MIN_SAMPLES samples, 0 = the
#              smallest group) | filterbyexpr (edgeR defaults) | total (>= min_counts)
#   DE_BLOCK   a sample-sheet column (flask, tank, family, animal) treated as a random
#              effect by limma (duplicateCorrelation) and as a fixed effect by DESeq2
#              and edgeR when it is not nested inside the tested factor
#   DE_SVA     k > 0: add k surrogate variables (sva::svaseq) to the design; refuses
#              when one tracks the tested factor (R2 > DE_SVA_MAX_R2)
#   DE_INTERACTIONS  "colA:colB": test every interaction coefficient; with
#              DE_INTERACTION_RESIDUALS=1 also run the main contrasts within each level
#              of the other column and screen the fold-change residuals (outer
#              DE_INTERACTION_TAIL fraction = candidates), as Small et al. 2017 did
filter_counts <- function(counts, group = NULL, min_counts = 10) {
  method <- tolower(ev("DE_FILTER", "cpm")); n0 <- nrow(counts)
  if (method == "total") {
    keep <- rowSums(counts) >= min_counts; label <- paste0("total counts >= ", min_counts)
  } else {
    suppressPackageStartupMessages(library(edgeR))
    if (method == "filterbyexpr") {
      keep <- filterByExpr(counts, group = group); label <- "edgeR filterByExpr"
    } else {
      min_n <- evn("DE_MIN_SAMPLES", 0)
      if (min_n <= 0) min_n <- if (is.null(group)) 2 else max(2, min(table(group)))
      min_cpm <- evn("DE_MIN_CPM", 2)
      keep <- rowSums(edgeR::cpm(counts) >= min_cpm) >= min_n
      label <- sprintf("CPM >= %s in >= %d samples", format(min_cpm), as.integer(min_n))
    }
  }
  msg("gene filter:", label, "-", sum(keep), "of", n0, "kept")
  list(counts = counts[keep, , drop = FALSE], filter = data.frame(method = label, n_before = n0, n_after = sum(keep)))
}

add_block <- function(coldata, design, factor_name, method) {
  b <- ev("DE_BLOCK"); if (!nzchar(b)) return(list(coldata = coldata, design = design, block = NULL))
  if (!b %in% names(coldata)) stop("DE_BLOCK '", b, "' is not a column of the sample sheet")
  blk <- factor(coldata[[b]])
  if (all(table(blk) == 1)) { msg("DE_BLOCK", b, "has one sample per level: ignored"); return(list(coldata = coldata, design = design, block = NULL)) }
  nested <- all(rowSums(table(blk, coldata[[factor_name]]) > 0) == 1)
  if (method == "limma") return(list(coldata = coldata, design = design, block = blk, name = b))
  if (b %in% all.vars(design)) return(list(coldata = coldata, design = design, block = NULL, name = b))
  if (nested) {
    msg("DE_BLOCK", b, "is nested inside", factor_name, ": DESeq2/edgeR cannot fit it (use DE_METHOD=limma for a random effect); ignored")
    return(list(coldata = coldata, design = design, block = NULL, name = b))
  }
  msg("DE_BLOCK", b, "added to the design as a fixed effect (", method, "has no random effects)")
  list(coldata = coldata, design = update(design, as.formula(paste("~ . +", b))), block = NULL, name = b)
}

add_sva <- function(counts, coldata, design, factor_name) {
  k <- evn("DE_SVA", 0)
  if (k <= 0 || !has_pkg("sva")) return(list(coldata = coldata, design = design, sv = NULL))
  mod  <- model.matrix(design, coldata)
  mod0 <- model.matrix(update(design, as.formula(paste("~ . -", factor_name))), coldata)
  sv <- sva::svaseq(as.matrix(counts), mod, mod0, n.sv = k)$sv
  if (is.null(dim(sv))) sv <- matrix(sv, ncol = 1)
  colnames(sv) <- paste0("SV", seq_len(ncol(sv)))
  for (j in seq_len(ncol(sv))) {
    r2 <- summary(lm(sv[, j] ~ coldata[[factor_name]]))$r.squared
    msg(sprintf("surrogate variable SV%d: R2 with %s = %.2f", j, factor_name, r2))
    if (r2 > evn("DE_SVA_MAX_R2", 0.5))
      stop(sprintf("SV%d tracks %s (R2 = %.2f): it would absorb the effect you test. Lower DE_SVA, add the real covariate to DE_DESIGN, or check the design.", j, factor_name, r2))
  }
  coldata <- cbind(coldata, sv)
  list(coldata = coldata, design = update(design, as.formula(paste("~ . +", paste(colnames(sv), collapse = " + ")))), sv = sv)
}

# the three engines on one design; `coefs` = extra coefficient names to report (interactions)
run_de_engine <- function(counts, coldata, design, factor_name, contrasts, method, shrink, block = NULL, coefs = character(0)) {
  res <- list(); ires <- list()
  std <- function(tt, lfc, stat, p, padj, base) {
    r <- data.frame(baseMean = base, log2FoldChange = lfc, stat = stat, pvalue = p, padj = padj, row.names = rownames(tt))
    r[order(r$padj), ] }
  if (method == "deseq2") {
    suppressPackageStartupMessages(library(DESeq2))
    dds <- DESeqDataSetFromMatrix(counts, coldata, design = design)
    dds <- DESeq(dds, quiet = TRUE)
    vst_m <- tryCatch(assay(vst(dds, blind = TRUE)), error = function(e) log2(counts(dds, normalized = TRUE) + 1))
    do_shrink <- shrink && has_pkg("apeglm")
    for (con in contrasts) {
      alt <- con[1]; ref <- con[2]
      r <- results(dds, contrast = c(factor_name, alt, ref), alpha = ALPHA)
      if (do_shrink) safe_plot({
        coefn <- paste0(factor_name, "_", alt, "_vs_", ref)
        d2 <- dds
        if (!coefn %in% resultsNames(d2)) { d2[[factor_name]] <- relevel(d2[[factor_name]], ref = ref); d2 <- nbinomWaldTest(d2, quiet = TRUE) }
        sh <- lfcShrink(d2, coef = coefn, type = "apeglm", quiet = TRUE)
        r$log2FoldChange_shrunk <- sh$log2FoldChange[match(rownames(r), rownames(sh))]
      })
      res[[paste0(alt, "_vs_", ref)]] <- as.data.frame(r[order(r$padj), ])
    }
    for (cf in coefs) {
      hit <- resultsNames(dds)[gsub("[^A-Za-z0-9]", ".", resultsNames(dds)) == gsub("[^A-Za-z0-9]", ".", cf)]
      if (length(hit) == 1) ires[[cf]] <- as.data.frame(results(dds, name = hit, alpha = ALPHA))[order(results(dds, name = hit)$padj), ]
    }
    return(list(results = res, interactions = ires, vst = vst_m, fit = dds, method = "deseq2"))
  }
  if (method == "edger") {
    suppressPackageStartupMessages(library(edgeR))
    fit_one <- function(cd) {
      mm <- model.matrix(design, data = cd); y <- estimateDisp(calcNormFactors(DGEList(counts, samples = cd)), mm)
      list(fit = glmQLFit(y, mm), y = y, mm = mm) }
    base <- fit_one(coldata)
    cpm_m <- edgeR::cpm(base$y, log = TRUE, prior.count = 2)
    for (con in contrasts) {
      alt <- con[1]; ref <- con[2]
      cd2 <- coldata; cd2[[factor_name]] <- relevel(factor(cd2[[factor_name]]), ref = ref)
      f2 <- fit_one(cd2); coefn <- paste0(factor_name, alt)
      tt <- topTags(glmQLFTest(f2$fit, coef = coefn), n = Inf)$table
      res[[paste0(alt, "_vs_", ref)]] <- std(tt, tt$logFC, tt$F * sign(tt$logFC), tt$PValue, tt$FDR, 2^tt$logCPM)
    }
    for (cf in coefs) if (cf %in% colnames(base$mm)) {
      tt <- topTags(glmQLFTest(base$fit, coef = cf), n = Inf)$table
      ires[[cf]] <- std(tt, tt$logFC, tt$F * sign(tt$logFC), tt$PValue, tt$FDR, 2^tt$logCPM)
    }
    return(list(results = res, interactions = ires, vst = cpm_m, fit = base$fit, method = "edger"))
  }
  if (method == "limma") {
    suppressPackageStartupMessages({ library(edgeR); library(limma) })
    y <- calcNormFactors(DGEList(counts, samples = coldata))
    fit_one <- function(cd) {
      mm <- model.matrix(design, data = cd); v <- voom(y, mm)
      cor1 <- if (!is.null(block)) duplicateCorrelation(v, mm, block = block)$consensus else NA
      if (!is.null(block) && is.finite(cor1) && abs(cor1) < 0.99) {   # random effect: the consensus correlation within blocks
        v <- voom(y, mm, block = block, correlation = cor1)
        cor2 <- duplicateCorrelation(v, mm, block = block)$consensus
        if (is.finite(cor2) && abs(cor2) < 0.99) cor1 <- cor2
        fit <- eBayes(lmFit(v, mm, block = block, correlation = cor1))
        attr(fit, "block_correlation") <- cor1
      } else {
        # too few samples per block (often inside a within-level contrast) to estimate the
        # correlation: fit without the random effect rather than stop
        if (!is.null(block)) msg("DE_BLOCK: the within-block correlation cannot be estimated here (", format(cor1), "); fitted without the block")
        fit <- eBayes(lmFit(v, mm)); attr(fit, "block_correlation") <- NA_real_
      }
      list(fit = fit, v = v, mm = mm) }
    base <- fit_one(coldata)
    if (!is.null(block) && is.finite(attr(base$fit, "block_correlation"))) msg(sprintf("limma duplicateCorrelation within DE_BLOCK: consensus correlation %.3f", attr(base$fit, "block_correlation")))
    for (con in contrasts) {
      alt <- con[1]; ref <- con[2]
      cd2 <- coldata; cd2[[factor_name]] <- relevel(factor(cd2[[factor_name]]), ref = ref)
      f2 <- fit_one(cd2)
      tt <- topTable(f2$fit, coef = paste0(factor_name, alt), n = Inf, sort.by = "none")
      res[[paste0(alt, "_vs_", ref)]] <- std(tt, tt$logFC, tt$t, tt$P.Value, tt$adj.P.Val, 2^tt$AveExpr)
    }
    for (cf in coefs) if (cf %in% colnames(base$mm)) {
      tt <- topTable(base$fit, coef = cf, n = Inf, sort.by = "none")
      ires[[cf]] <- std(tt, tt$logFC, tt$t, tt$P.Value, tt$adj.P.Val, 2^tt$AveExpr)
    }
    return(list(results = res, interactions = ires, vst = base$v$E, fit = base$fit, method = "limma"))
  }
  stop("DE_METHOD must be deseq2, edger or limma (got '", method, "')")
}

# the fold-change residual screen of Small et al. 2017: regress the contrast's
# log2FC in level B on level A; genes in the outer tails of the residuals are
# candidates for a level-by-contrast interaction
interaction_residuals <- function(rA, rB, tail = evn("DE_INTERACTION_TAIL", 0.0125)) {
  g <- intersect(rownames(rA), rownames(rB))
  d <- data.frame(gene = g, lfc_A = rA[g, "log2FoldChange"], lfc_B = rB[g, "log2FoldChange"])
  d <- d[is.finite(d$lfc_A) & is.finite(d$lfc_B), ]
  fit <- lm(lfc_B ~ lfc_A, data = d)
  d$residual <- residuals(fit)
  q <- quantile(d$residual, c(tail, 1 - tail))
  d$candidate <- ifelse(d$residual <= q[1], "lower_tail", ifelse(d$residual >= q[2], "upper_tail", ""))
  attr(d, "slope") <- unname(coef(fit)[2]); attr(d, "intercept") <- unname(coef(fit)[1])
  d[order(-abs(d$residual)), ]
}

run_de <- function(counts, coldata, design, factor_name, contrasts,
                   method = tolower(ev("DE_METHOD", "deseq2")), min_counts = 10,
                   shrink = evn("LFC_SHRINK", 1) == 1, interactions = list()) {
  counts <- round(as.matrix(counts))
  flt <- filter_counts(counts, group = coldata[[factor_name]], min_counts = min_counts); counts <- flt$counts
  blk <- add_block(coldata, design, factor_name, method); coldata <- blk$coldata; design <- blk$design
  sva <- add_sva(counts, coldata, design, factor_name); coldata <- sva$coldata; design <- sva$design
  # interaction terms: make sure both main effects are in the design, then collect coefficient names
  coefs <- character(0)
  for (ia in interactions) {
    for (q in ia) if (!q %in% all.vars(design)) design <- update(design, as.formula(paste("~ . +", q)))
    design <- update(design, as.formula(paste("~ . +", paste(ia, collapse = ":"))))
    la <- levels(coldata[[ia[1]]])[-1]; lb <- levels(coldata[[ia[2]]])[-1]
    coefs <- c(coefs, as.vector(outer(paste0(ia[1], la), paste0(ia[2], lb), paste, sep = ":")))
  }
  if (length(coefs)) msg("interaction coefficients:", paste(coefs, collapse = ", "))
  plain  <- Filter(function(con) is.null(attr(con, "within")), contrasts)
  within <- Filter(function(con) !is.null(attr(con, "within")), contrasts)
  out <- run_de_engine(counts, coldata, design, factor_name, plain, method, shrink, blk$block, coefs)
  out$filter <- flt$filter; out$sv <- sva$sv; out$block <- blk$name; out$design <- design
  # within-level contrasts: the same model on the samples of that level, minus that column
  run_within <- function(con, col, lev) {
    keep <- as.character(coldata[[col]]) == lev
    cd <- droplevels(coldata[keep, , drop = FALSE])
    if (nlevels(cd[[factor_name]]) < 2 || !all(con %in% levels(cd[[factor_name]])) || any(table(cd[[factor_name]]) < 2)) {
      msg("skip", paste0(con[1], "_vs_", con[2], "@", col, "=", lev), "- not enough samples per level inside", lev); return(NULL) }
    d2 <- design
    for (tm in attr(terms(design), "term.labels")) if (grepl(paste0("(^|:)", col, "(:|$)"), tm)) d2 <- update(d2, as.formula(paste("~ . -", tm)))
    r <- run_de_engine(counts[, keep, drop = FALSE], cd, d2, factor_name, list(con), method, shrink,
                       if (!is.null(blk$block)) droplevels(blk$block[keep]) else NULL)
    r$results[[1]]
  }
  for (con in within) {
    w <- attr(con, "within"); r <- run_within(con, w[1], w[2])
    if (!is.null(r)) out$results[[paste0(con[1], "_vs_", con[2], "@", w[1], "=", w[2])]] <- r
  }
  # the residual screen: main contrasts within every level of the other interaction column
  out$interaction_residuals <- list()
  if (length(interactions) && evn("DE_INTERACTION_RESIDUALS", 0) == 1) for (ia in interactions) {
    other <- setdiff(ia, factor_name); if (length(other) != 1) next
    for (con in plain) {
      levs <- levels(coldata[[other]]); rs <- list()
      for (lev in levs) { r <- run_within(con, other, lev); if (!is.null(r)) { rs[[lev]] <- r
        out$results[[paste0(con[1], "_vs_", con[2], "@", other, "=", lev)]] <- r } }
      if (length(rs) >= 2) for (i in seq_len(length(rs) - 1)) for (j in (i + 1):length(rs)) {
        key <- paste0(con[1], "_vs_", con[2], "|", other, "=", names(rs)[j], "_on_", names(rs)[i])
        out$interaction_residuals[[key]] <- interaction_residuals(rs[[i]], rs[[j]])
      }
    }
  }
  out
}

# Write what run_de() produced beyond the main contrasts: interaction tables,
# residual screens (table + scatter), the gene-filter line and surrogate variables.
write_de_extras <- function(de, od, prefix = "de_", feature = "gene") {
  if (!is.null(de$filter)) write_tsv(de$filter, file.path(od, "gene_filter.tsv"))
  if (!is.null(de$sv)) write_tsv(data.frame(sample_id = rownames(de$sv), round(de$sv, 4)), file.path(od, "surrogate_variables.tsv"))
  for (cf in names(de$interactions)) {
    r <- de$interactions[[cf]]
    write.table(cbind(setNames(data.frame(rownames(r)), feature), r), file.path(od, paste0(prefix, "interaction_", gsub("[^A-Za-z0-9]", "_", cf), ".tsv")), sep = "\t", quote = FALSE, row.names = FALSE)
    msg("interaction", cf, ":", sum(r$padj < ALPHA, na.rm = TRUE), "at padj <", ALPHA)
  }
  for (key in names(de$interaction_residuals)) {
    d <- de$interaction_residuals[[key]]; safe <- gsub("[^A-Za-z0-9]", "_", key)
    write_tsv(d, file.path(od, paste0(prefix, "residuals_", safe, ".tsv")))
    msg("residual screen", key, ":", sum(d$candidate != ""), "candidate", paste0(feature, "s"), "in the outer tails (slope", round(attr(d, "slope"), 2), ")")
    safe_plot(save_plot(ggplot(d, aes(lfc_A, lfc_B, colour = candidate != "")) + geom_point(alpha = 0.5, size = 1) +
      geom_abline(slope = 1, intercept = 0, linetype = 2) + geom_abline(slope = attr(d, "slope"), intercept = attr(d, "intercept")) +
      scale_colour_manual(values = c("grey60", "firebrick"), guide = "none") + theme_bw() +
      labs(x = paste("log2FC in", sub(".*=", "", sub("_on_.*", "", key)) ), y = paste("log2FC in", sub(".*_on_", "", key)),
           title = paste("Fold-change residual screen:", sub("\\\\|.*", "", key)), subtitle = "dashed = identity; solid = fit; red = outer tails"),
      file.path(od, paste0(prefix, "residuals_", safe, ".pdf")), w = 6, h = 6))
  }
  invisible(NULL)
}

# ---- whole-transcriptome ordination and perMANOVA (DE_PERMANOVA=1) -------------------
# nMDS on Bray-Curtis distances of TMM-normalised CPM, vegan::adonis2 on every term of
# the design (plus batch columns and DE_BLOCK when present), and a dispersion test per
# factor, as in Small et al. 2017. Writes <label>variance_partition.tsv,
# <label>dispersion_tests.tsv and <label>nmds.pdf into `od`.
ordination_permanova <- function(counts, coldata, design, od, label = "", colour = NULL) {
  if (evn("DE_PERMANOVA", 0) != 1) return(invisible(NULL))
  if (!has_pkg("vegan")) return(invisible(NULL))
  suppressPackageStartupMessages(library(edgeR))
  counts <- round(as.matrix(counts)); counts <- counts[rowSums(counts) > 0, , drop = FALSE]
  cpm_m <- edgeR::cpm(calcNormFactors(DGEList(counts)))
  d <- vegan::vegdist(t(cpm_m), method = "bray")
  terms <- attr(terms(design), "term.labels")
  extra <- setdiff(intersect(c("prep_batch", "seq_batch", "batch", ev("DE_BLOCK")), names(coldata)), all.vars(design))
  extra <- extra[nzchar(extra)]
  terms <- c(terms, extra)
  for (tm in c(all.vars(design), extra)) if (is.character(coldata[[tm]])) coldata[[tm]] <- factor(coldata[[tm]])
  fml <- as.formula(paste("d ~", paste(terms, collapse = " + "))); environment(fml) <- environment()
  set.seed(SEED)
  ad <- tryCatch(vegan::adonis2(fml, data = coldata, permutations = 999, by = "terms"),
                 error = function(e) { msg("perMANOVA skipped:", conditionMessage(e)); NULL })
  if (is.null(ad)) return(invisible(NULL))
  vp <- data.frame(term = rownames(ad), df = ad$Df, R2 = round(ad$R2, 4), F = round(ad$F, 3), p = ad[["Pr(>F)"]])
  write_tsv(vp, file.path(od, paste0(label, "variance_partition.tsv")))
  disp <- list()
  for (tm in terms[!grepl(":", terms)]) if (is.factor(coldata[[tm]]) && nlevels(coldata[[tm]]) > 1) safe_plot({
    bd <- vegan::betadisper(d, coldata[[tm]]); pt <- vegan::permutest(bd, permutations = 999)
    disp[[tm]] <- data.frame(term = tm, F = round(pt$tab$F[1], 3), p = pt$tab[["Pr(>F)"]][1]) })
  if (length(disp)) write_tsv(bind_rows(disp), file.path(od, paste0(label, "dispersion_tests.tsv")))
  safe_plot({
    set.seed(SEED); mds <- vegan::metaMDS(d, k = 2, trace = 0, try = 20, trymax = 50)
    pd <- data.frame(mds$points, coldata[rownames(mds$points), , drop = FALSE]); pd$sample_id <- rownames(pd)
    cl <- if (!is.null(colour)) colour else terms[1]
    save_plot(ggplot(pd, aes(MDS1, MDS2, colour = .data[[cl]], label = sample_id)) + geom_point(size = 3) +
                geom_text(vjust = -1, size = 3) + theme_bw() +
                ggtitle(paste0("nMDS on Bray-Curtis of TMM CPM (stress ", round(mds$stress, 3), ")")),
              file.path(od, paste0(label, "nmds.pdf")), w = 7, h = 6)
  })
  msg("perMANOVA:", paste(sprintf("%s R2=%.3f p=%s", vp$term, vp$R2, format(vp$p)), collapse = "; "))
  invisible(vp)
}

# ---- sex: check the sheet against the data, and list sex-biased features ------------
# `sex_genes` = feature ids on the sex chromosome (SEX_CHROM in the GTF) or from
# SEX_GENES_TSV. Ward clustering on those features into two groups is compared with
# the `sex` column; mismatches are written and warned about (Small et al. 2017 did
# this on chromosome 19 genes after PCR sexing).
sex_genes_from_gtf <- function(chrom = ev("SEX_CHROM"), gtf = ev("GENOME_GTF")) {
  if (!nzchar(chrom) || !nzchar(gtf) || !file.exists(gtf)) return(character(0))
  l <- readLines(gtf, warn = FALSE); l <- l[!startsWith(l, "#")]
  f <- strsplit(l, "\t", fixed = TRUE)
  on <- vapply(f, function(x) length(x) >= 9 && x[1] == chrom && x[3] == "gene", logical(1))
  unique(sub('.*gene_id "([^"]+)".*', "\\1", vapply(f[on], `[`, "", 9)))
}
sex_check <- function(vst_m, coldata, od, label = "") {
  if (!"sex" %in% names(coldata)) return(invisible(NULL))
  sg <- character(0)
  tsv <- ev("SEX_GENES_TSV")
  if (nzchar(tsv) && file.exists(tsv)) { s <- read.delim(tsv, stringsAsFactors = FALSE); sg <- s[[ncol(s)]] }
  if (!length(sg)) sg <- sex_genes_from_gtf()
  sg <- intersect(sg, rownames(vst_m))
  if (length(sg) < 10) { msg("sex check skipped: fewer than 10 sex-chromosome features found (set SEX_CHROM or SEX_GENES_TSV)"); return(invisible(NULL)) }
  cl <- cutree(hclust(dist(t(vst_m[sg, , drop = FALSE])), method = "ward.D2"), k = 2)
  tab <- table(cluster = cl, sex = coldata[rownames(vst_m[1, , drop = FALSE]) |> colnames(), "sex"][match(names(cl), rownames(coldata))])
  # map each cluster to the sex that dominates it
  guess <- apply(tab, 1, function(x) names(x)[which.max(x)])
  chk <- data.frame(sample_id = names(cl), sex_sheet = coldata[names(cl), "sex"], cluster = cl, sex_data = guess[as.character(cl)])
  chk$mismatch <- chk$sex_sheet != chk$sex_data
  write_tsv(chk, file.path(od, paste0(label, "sex_check.tsv")))
  if (any(chk$mismatch)) cat("\n!!!! SEX WARNING:", sum(chk$mismatch), "sample(s) cluster with the other sex on", length(sg), "sex-chromosome features:",
                             paste(chk$sample_id[chk$mismatch], collapse = ", "), "- check the sample sheet before trusting the model.\n\n")
  else msg("sex check: sheet and", length(sg), "sex-chromosome features agree for all", nrow(chk), "samples")
  invisible(chk)
}

# Metadata column used to split an atlas by species (cross-species tools, 17,
# WGCNA_BY, CYTOTRACE_BY): NULL when the object has no such column.
species_col <- function(obj, col = ev("CROSS_SPECIES_COL", "species")) {
  if (col %in% colnames(obj@meta.data) && length(unique(obj@meta.data[[col]])) > 1) col else NULL
}
