# tools/compare_published.R - does our DE list agree with a published one?
#
# In plain words:
#   Small et al. 2017 compared their stickleback gut genes with Rawls et al. 2004
#   (zebrafish) through orthologs and asked two things: do the significant genes
#   overlap more than chance (Fisher's exact test on the shared universe), and do
#   the fold changes go the same way (Kendall's tau on shared genes)? This tool
#   does exactly that for any pair of tables, with an optional ortholog table in
#   between, and draws the scatter.
#
# Usage (inside the R env):
#   Rscript tools/compare_published.R --ours <de_X.tsv> --published <table.tsv>
#          [--ours-id gene --ours-lfc log2FoldChange --ours-padj padj]
#          [--pub-id <col> --pub-lfc <col> --pub-padj <col> | --pub-list]
#          [--orthologs <ORTHOLOG_TABLE> --pub-species <column name in the ortholog table>]
#          [--alpha 0.05 --out <dir>]
# --pub-list: the published file is a plain list of significant gene ids (one per line), so
#             only the overlap test runs. Output: compare_published.tsv + scatter pdf in --out
#             (default ${OUT}/compare_published/).
setwd(file.path(dirname(sub("--file=", "", grep("--file=", commandArgs(), value = TRUE))), "..", "scripts"))
source("wf_common.R")
a <- commandArgs(trailingOnly = TRUE)
opt <- function(k, d = NULL) { i <- which(a == paste0("--", k)); if (length(i)) a[i + 1] else d }
flag <- function(k) paste0("--", k) %in% a
ours_f <- opt("ours"); pub_f <- opt("published")
if (is.null(ours_f) || is.null(pub_f)) stop("need --ours and --published")
alpha <- as.numeric(opt("alpha", ALPHA))
od <- opt("out", file.path(ev("OUT", file.path(WORK, "analysis", "output")), "compare_published")); dir.create(od, recursive = TRUE, showWarnings = FALSE)

ours <- read.delim(ours_f, stringsAsFactors = FALSE, check.names = FALSE)
oid <- opt("ours-id", "gene"); olfc <- opt("ours-lfc", "log2FoldChange"); opadj <- opt("ours-padj", "padj")
ours <- data.frame(gene = ours[[oid]], lfc = ours[[olfc]], padj = ours[[opadj]], stringsAsFactors = FALSE)
if (flag("pub-list")) {
  pub <- data.frame(gene = trimws(readLines(pub_f, warn = FALSE)), lfc = NA, padj = 0, stringsAsFactors = FALSE); pub <- pub[nzchar(pub$gene), ]
} else {
  p <- read.delim(pub_f, stringsAsFactors = FALSE, check.names = FALSE)
  pid <- opt("pub-id", names(p)[1]); plfc <- opt("pub-lfc"); ppadj <- opt("pub-padj")
  pub <- data.frame(gene = p[[pid]], lfc = if (!is.null(plfc)) p[[plfc]] else NA, padj = if (!is.null(ppadj)) p[[ppadj]] else NA, stringsAsFactors = FALSE)
}
# map the published ids onto ours through the ortholog table when the species differ
orth <- opt("orthologs", ev("ORTHOLOG_TABLE"))
if (nzchar(orth) && file.exists(orth) && !is.null(opt("pub-species"))) {
  ot <- read.delim(orth, stringsAsFactors = FALSE); pc <- opt("pub-species")
  if (!pc %in% names(ot)) stop("--pub-species must name a column of the ortholog table: ", paste(names(ot), collapse = ", "))
  pub$gene <- ot[[1]][match(pub$gene, ot[[pc]])]; pub <- pub[!is.na(pub$gene), ]
  msg(nrow(pub), "published genes mapped to ours through", basename(orth))
}
pub <- pub[!duplicated(pub$gene), ]; ours <- ours[!duplicated(ours$gene) & !is.na(ours$gene), ]

shared <- intersect(ours$gene, pub$gene)
universe <- if (flag("pub-list") || all(is.na(pub$padj))) ours$gene else shared
sig_o <- ours$gene[!is.na(ours$padj) & ours$padj < alpha & ours$gene %in% universe]
sig_p <- if (all(is.na(pub$padj))) pub$gene else pub$gene[!is.na(pub$padj) & pub$padj < alpha]
sig_p <- sig_p[sig_p %in% universe]
both <- intersect(sig_o, sig_p)
ft <- fisher.test(matrix(c(length(both), length(sig_o) - length(both), length(sig_p) - length(both),
                           length(universe) - length(union(sig_o, sig_p))), 2), alternative = "greater")
res <- data.frame(metric = c("universe", "significant_ours", "significant_published", "overlap", "expected_overlap", "fisher_odds_ratio", "fisher_p"),
                  value = c(length(universe), length(sig_o), length(sig_p), length(both),
                            round(length(sig_o) * length(sig_p) / max(1, length(universe)), 1), round(unname(ft$estimate), 2), signif(ft$p.value, 3)))
if (!all(is.na(pub$lfc))) {
  m <- merge(ours[ours$gene %in% shared, ], pub, by = "gene", suffixes = c("_ours", "_pub")); m <- m[is.finite(m$lfc_ours) & is.finite(m$lfc_pub), ]
  kt <- cor.test(m$lfc_ours, m$lfc_pub, method = "kendall")
  same <- mean(sign(m$lfc_ours) == sign(m$lfc_pub))
  res <- rbind(res, data.frame(metric = c("shared_with_fold_change", "kendall_tau", "kendall_p", "same_direction_fraction"),
                               value = c(nrow(m), round(unname(kt$estimate), 3), signif(kt$p.value, 3), round(same, 3))))
  safe_plot(save_plot(ggplot(m, aes(lfc_pub, lfc_ours, colour = gene %in% both)) + geom_point(alpha = 0.5, size = 1) + geom_hline(yintercept = 0) + geom_vline(xintercept = 0) +
    scale_colour_manual(values = c("grey60", "firebrick"), name = "significant in both") + theme_bw() +
    labs(x = "published log2FC", y = "our log2FC", title = sprintf("Kendall tau = %.2f (p = %s), %d shared genes", kt$estimate, format(signif(kt$p.value, 2)), nrow(m))),
    file.path(od, "compare_published_scatter.pdf"), w = 7, h = 6))
  write_tsv(m[order(-abs(m$lfc_ours)), ], file.path(od, "compare_published_shared_genes.tsv"))
}
write_tsv(res, file.path(od, "compare_published.tsv")); print(res, row.names = FALSE)
writeLines(both, file.path(od, "compare_published_overlap_genes.txt"))
msg("wrote", file.path(od, "compare_published.tsv"))
