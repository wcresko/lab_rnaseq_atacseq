#!/usr/bin/env Rscript
# tools/make_cc_genes.R - species cell-cycle gene list for 05 (CC_GENES_TSV).
# Maps Seurat's human S and G2M gene sets (cc.genes.updated.2019, Tirosh 2016)
# through ORTHOLOG_TABLE to this species' gene ids.
# Usage: Rscript make_cc_genes.R <ORTHOLOG_TABLE> <out.tsv>
# Output: phase<TAB>gene ; check the counts printed - fewer than ~20 genes per
# phase makes the scores noisy (consider adding orthologs by hand).
suppressPackageStartupMessages(library(Seurat))
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2) stop("usage: make_cc_genes.R <ortholog_table.tsv> <out.tsv>")
orth <- read.delim(args[1], stringsAsFactors = FALSE)
if ("one_to_one" %in% names(orth)) orth <- orth[orth$one_to_one %in% TRUE, ]
orth <- orth[!is.na(orth$human), ]
s   <- cc.genes.updated.2019$s.genes
g2m <- cc.genes.updated.2019$g2m.genes
map <- function(genes, phase) {
  hit <- orth[toupper(orth$human) %in% genes, ]
  data.frame(phase = phase, gene = unique(hit$gene), human = hit$human[match(unique(hit$gene), hit$gene)])
}
out <- rbind(map(s, "S"), map(g2m, "G2M"))
message("S: ", sum(out$phase == "S"), " of ", length(s), " ; G2M: ", sum(out$phase == "G2M"), " of ", length(g2m))
write.table(out, args[2], sep = "\t", quote = FALSE, row.names = FALSE)
message("wrote ", args[2], " - set CC_GENES_TSV in config.sh")
