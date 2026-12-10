# tools/rename_matrix.R - rename a Seurat object's genes to another species'
# symbols through an ortholog table (e.g. pipefish LOC ids -> zebrafish names),
# keeping 1:1 pairs only, as Healey et al. 2026 did before cross-species work.
#
# In plain words:
#   Cross-species integration needs every species to use the same gene names.
#   This rewrites one object's gene ids using a column of ORTHOLOG_TABLE
#   (zebrafish by default), drops genes without a 1:1 partner, and writes a
#   new object plus a table of what was renamed.
#
# Usage (from scripts/, R env):
#   Rscript ../tools/rename_matrix.R <in.rds> <out.rds> [column=zebrafish] [ortholog_table]
source("wf_common.R")
a <- commandArgs(trailingOnly = TRUE); if (length(a) < 2) stop("usage: rename_matrix.R <in.rds> <out.rds> [column] [ortholog_table]")
col <- if (length(a) >= 3) a[3] else "zebrafish"
ortho <- if (length(a) >= 4) read.delim(a[4], stringsAsFactors = FALSE) else read_orthologs()
if (is.null(ortho) || !col %in% names(ortho)) stop("ortholog table lacks column ", col)
obj <- JoinLayers(readRDS(a[1])); DefaultAssay(obj) <- "RNA"
m <- ortho[!is.na(ortho[[col]]) & nzchar(ortho[[col]]), c("gene", col)]
if ("one_to_one" %in% names(ortho)) m <- m[ortho$one_to_one[match(m$gene, ortho$gene)] %in% TRUE, ]
m <- m[!duplicated(m$gene) & !duplicated(m[[col]]), ]
cts <- LayerData(obj, layer = "counts"); keep <- rownames(cts) %in% m$gene
cts <- cts[keep, ]; rownames(cts) <- m[[col]][match(rownames(cts), m$gene)]
new <- CreateSeuratObject(cts, meta.data = obj@meta.data)
for (r in names(obj@reductions)) new[[r]] <- obj[[r]]
msg(sum(keep), "of", nrow(obj), "genes renamed to", col, "symbols (1:1)")
write_tsv(data.frame(original = m$gene[m$gene %in% rownames(obj)], renamed = m[[col]][m$gene %in% rownames(obj)]), sub("\\.rds$", "_renaming.tsv", a[2]))
saveRDS(new, a[2]); msg("wrote", a[2])
