# helper.R - loaded before every test file: source wf_common.R without a run folder
Sys.setenv(WORK = tempdir())
if (!requireNamespace("Seurat", quietly = TRUE)) Sys.setenv(WF_NO_SEURAT = "1")
suppressPackageStartupMessages(source(file.path("..", "..", "scripts", "wf_common.R"), chdir = TRUE))
sheet <- function(n_per = 3, levels = c("ctrl", "trt"), extra = NULL) {
  st <- data.frame(sample_id = paste0(rep(levels, each = n_per), "_", seq_len(n_per)), fastq_sample = "x",
                   condition = rep(levels, each = n_per), replicate = rep(seq_len(n_per), length(levels)), stringsAsFactors = FALSE)
  if (!is.null(extra)) st <- cbind(st, extra)
  st
}
counts_matrix <- function(coldata, n_genes = 300, seed = 1) {
  set.seed(seed); n <- nrow(coldata)
  mu <- exp(rnorm(n_genes, 4, 1.5))
  m <- sapply(seq_len(n), function(j) rnbinom(n_genes, mu = mu, size = 5))
  rownames(m) <- paste0("g", seq_len(n_genes)); colnames(m) <- coldata$sample_id
  m[1:10, coldata$condition == "trt"] <- m[1:10, coldata$condition == "trt"] * 6   # 10 true DE genes
  m
}
