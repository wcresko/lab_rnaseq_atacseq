# tools/make_stress_genes.R - the dissociation-stress gene list for this species.
#
# In plain words:
#   Dissociation switches on a known set of immediate-early and heat-shock
#   genes (van den Brink et al. 2017). Scoring cells on this set (03, 06) shows
#   which samples were handled roughly and which clusters are artefacts of the
#   prep. The human symbols are mapped to this species through ORTHOLOG_TABLE.
#
# Usage:  Rscript tools/make_stress_genes.R [out.tsv]
#   needs ORTHOLOG_TABLE (gene, human, ...) in config.sh; writes one gene id per
#   line to out.tsv (default ${LAB_SHARED}/markers/${SPECIES}/stress_genes.txt),
#   then set STRESS_GENES_TSV to it.
setwd(file.path(dirname(sub("--file=", "", grep("--file=", commandArgs(), value = TRUE))), "..", "scripts"))
source("wf_common.R")
# van den Brink 2017 (mouse muscle stem cells), the core set commonly used + heat shock
stress_human <- c("FOS","FOSB","JUN","JUNB","JUND","ATF3","EGR1","EGR2","EGR3","IER2","IER3","IER5","NR4A1","NR4A2","NR4A3",
  "DUSP1","DUSP2","DUSP5","DUSP6","KLF2","KLF4","KLF6","ZFP36","ZFP36L1","ZFP36L2","BTG2","PPP1R15A","GADD45B","GADD45G","CEBPB","CEBPD",
  "HSPA1A","HSPA1B","HSPA5","HSPA8","HSPB1","HSPH1","HSP90AA1","HSP90AB1","DNAJA1","DNAJB1","DNAJB4","HSPE1","HSPD1","BAG3","MCL1","SOCS3","CYR61","CTGF","MAFF","ID1","ID2","ID3","RHOB","SGK1","NFKBIA","NFKBIZ","TNFAIP3")
ortho <- read_orthologs(); if (is.null(ortho)) stop("set ORTHOLOG_TABLE first (tools/make_ortholog_table.R)")
hcol <- grep("human|hsap|homo", names(ortho), ignore.case = TRUE, value = TRUE)[1]
if (is.na(hcol)) hcol <- names(ortho)[2]
hits <- ortho$gene[toupper(ortho[[hcol]]) %in% stress_human]
hits <- unique(hits[!is.na(hits) & nzchar(hits)])
out <- commandArgs(trailingOnly = TRUE)[1]
if (is.na(out)) { d <- file.path(ev("LAB_SHARED", file.path(WORK, "ref")), "markers", ev("SPECIES")); dir.create(d, recursive = TRUE, showWarnings = FALSE); out <- file.path(d, "stress_genes.txt") }
writeLines(hits, out)
msg(length(hits), "of", length(stress_human), "stress genes mapped through", hcol, "->", out)
msg("set in config.sh (or the species preset):  export STRESS_GENES_TSV=", out)
