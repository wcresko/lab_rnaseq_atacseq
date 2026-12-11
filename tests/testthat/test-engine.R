test_that("filter_counts keeps expressed genes under each DE_FILTER", {
  skip_if_not_installed("edgeR")
  st <- sheet(3); m <- counts_matrix(st); m[11:20, ] <- 0
  withr::local_envvar(DE_FILTER = "cpm", DE_MIN_CPM = "2", DE_MIN_SAMPLES = "0")
  out <- capture.output(f <- filter_counts(m, group = st$condition))
  expect_lt(nrow(f$counts), nrow(m)); expect_false(any(rownames(f$counts) %in% paste0("g", 11:20))); expect_equal(f$filter$n_before, nrow(m))
  withr::local_envvar(DE_FILTER = "total"); capture.output(f2 <- filter_counts(m, min_counts = 10)); expect_false(any(rownames(f2$counts) %in% paste0("g", 11:20)))
  withr::local_envvar(DE_FILTER = "filterbyexpr"); capture.output(f3 <- filter_counts(m, group = st$condition)); expect_true(nrow(f3$counts) > 0)
})
test_that("interaction_residuals flags the outer tails", {
  set.seed(1); g <- paste0("g", 1:400); a <- rnorm(400); b <- a + rnorm(400, sd = 0.2); b[1:5] <- b[1:5] + 4
  rA <- data.frame(log2FoldChange = a, row.names = g); rB <- data.frame(log2FoldChange = b, row.names = g)
  d <- interaction_residuals(rA, rB, tail = 0.0125)
  expect_equal(sum(d$candidate != ""), 10); expect_true(all(paste0("g", 1:5) %in% d$gene[d$candidate == "upper_tail"]))
  expect_true(abs(attr(d, "slope") - 1) < 0.2)
})
test_that("run_de recovers planted DE genes with every engine that is installed", {
  st <- sheet(4); m <- counts_matrix(st)
  withr::local_envvar(DE_FILTER = "total", DE_BLOCK = "", DE_SVA = "0", LFC_SHRINK = "0", DE_ALPHA = "0.05", DE_FACTOR = "condition", DE_DESIGN = "~ condition", DE_REFERENCE = "", DE_CONTRASTS = "", DE_INTERACTIONS = "")
  ds <- design_spec(st)
  for (eng in c("deseq2", "edger", "limma")) {
    pkg <- c(deseq2 = "DESeq2", edger = "edgeR", limma = "limma")[[eng]]
    if (!requireNamespace(pkg, quietly = TRUE)) { message("skip ", eng); next }
    capture.output(de <- run_de(m, ds$coldata, ds$formula, "condition", ds$contrasts, method = eng, shrink = FALSE))
    r <- de$results[["trt_vs_ctrl"]]
    expect_true(all(c("baseMean", "log2FoldChange", "stat", "pvalue", "padj") %in% names(r)), info = eng)
    sig <- rownames(r)[!is.na(r$padj) & r$padj < 0.05]
    expect_gte(sum(paste0("g", 1:10) %in% sig), 8, label = paste(eng, "planted genes found"))
    expect_gte(sum(r[paste0("g", 1:10), "log2FoldChange"] > 1), 8, label = paste(eng, "planted genes with log2FC > 1"))   # NB noise: one planted gene can land below 1
    expect_equal(de$method, eng); expect_equal(nrow(de$filter), 1)
  }
})
test_that("run_de within-level contrasts and DE_BLOCK run on limma", {
  skip_if_not_installed("limma"); skip_if_not_installed("edgeR")
  st <- sheet(4, extra = data.frame(sex = rep(c("F", "M"), 4), tank = rep(c("t1", "t2", "t3", "t4"), 2), stringsAsFactors = FALSE)); m <- counts_matrix(st)
  withr::local_envvar(DE_FILTER = "total", DE_BLOCK = "tank", DE_SVA = "0", LFC_SHRINK = "0", DE_FACTOR = "condition", DE_DESIGN = "~ condition", DE_REFERENCE = "", DE_CONTRASTS = "trt_vs_ctrl;trt_vs_ctrl@sex=F", DE_INTERACTIONS = "")
  ds <- design_spec(st)
  capture.output(de <- run_de(m, ds$coldata, ds$formula, "condition", ds$contrasts, method = "limma", shrink = FALSE))
  expect_true(all(c("trt_vs_ctrl", "trt_vs_ctrl@sex=F") %in% names(de$results))); expect_equal(de$block, "tank")
})
