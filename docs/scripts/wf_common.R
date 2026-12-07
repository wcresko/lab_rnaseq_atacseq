# wf_common.R — shared setup sourced by every step script.
# All run-specific values come from config/config.sh via environment variables.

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

save_plot <- function(p, path, w = 10, h = 7) {
  ggsave(path, plot = p, width = w, height = h, limitsize = FALSE)
  # png twin for the run report (report.qmd embeds pngs)
  ggsave(sub("\\.pdf$", ".png", path), plot = p, width = w, height = h,
         dpi = 150, limitsize = FALSE)
  msg("wrote", path)
}
