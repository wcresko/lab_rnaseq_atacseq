# 17_cross_species_de.R - per-cluster differential expression BETWEEN SPECIES on
# a cross-species object (tools/cross_species_integrate.R), with 1:1 orthologs:
# for each shared cluster, CROSS_SPECIES_N cells per species (100 in Healey
# 2026), Wilcoxon FindMarkers, padj < 0.05 and |log2FC| > 1, both directions.
#
# In plain words:
#   Once cell types are matched across species, this asks which genes a cell
#   type expresses differently in one species than in another: the candidates
#   for evolved regulation. Equal cell numbers per species keep the test
#   balanced; 1:1:1 orthologs keep it honest.
#
# In:  CROSS_SPECIES_OBJECT (default ${DATA}/cross/cross_integrated.rds), ORTHOLOG_TABLE
# Out: ${DATA}/17_cross_species_de.rds, ${OUT}/17_cross_species_de/ (de_<cluster>_<A>_vs_<B>.tsv,
#      summary.tsv, n_de_by_cluster.pdf)
# Config: CROSS_SPECIES_COL (species), CROSS_SPECIES_N (100), CROSS_SPECIES_OBJECT

source("wf_common.R")
od <- outdir("17_cross_species_de")
f <- ev("CROSS_SPECIES_OBJECT", file.path(DATA, "cross", "cross_integrated.rds"))
stopifnot(file.exists(f)); obj <- JoinLayers(readRDS(f))
col <- ev("CROSS_SPECIES_COL", "species"); n_per <- evn("CROSS_SPECIES_N", 100)
stopifnot(col %in% colnames(obj@meta.data))
sp <- sort(unique(obj@meta.data[[col]])); if (length(sp) < 2) stop("need >= 2 levels of ", col)
grp <- if ("joint_celltype" %in% colnames(obj@meta.data)) "joint_celltype" else "seurat_clusters"
# 1:1 orthologs only (the object is already on shared ids; restrict to one_to_one when the table says so)
ortho <- read_orthologs()
if (!is.null(ortho) && "one_to_one" %in% names(ortho)) { keep <- intersect(rownames(obj), ortho$gene[ortho$one_to_one]); if (length(keep) > 500) { obj <- obj[keep, ]; msg(length(keep), "1:1 ortholog genes kept") } }
Idents(obj) <- obj@meta.data[[grp]]
rows <- list(); summ <- list()
for (cl in levels(obj)) {
  cells_by <- split(colnames(obj)[Idents(obj) == cl], obj@meta.data[[col]][Idents(obj) == cl])
  if (any(!sp %in% names(cells_by)) || any(lengths(cells_by[sp]) < 20)) { msg("skip", cl, "- fewer than 20 cells in some species"); next }
  set.seed(SEED); pick <- lapply(cells_by[sp], function(x) if (length(x) > n_per) sample(x, n_per) else x)
  for (i in seq_along(sp)) for (j in seq_along(sp)) if (i < j) {
    r <- FindMarkers(obj, ident.1 = pick[[sp[i]]], ident.2 = pick[[sp[j]]], test.use = "wilcox", logfc.threshold = 0, min.pct = 0.1, verbose = FALSE)
    r <- cbind(gene = rownames(r), r); sig <- r[r$p_val_adj < 0.05 & abs(r$avg_log2FC) > 1, ]
    key <- paste0(cl, "_", sp[i], "_vs_", sp[j])
    write_tsv(r[order(r$p_val_adj), ], file.path(od, paste0("de_", gsub("[^A-Za-z0-9]", "_", key), ".tsv")))
    rows[[key]] <- sig; summ[[key]] <- data.frame(cluster = cl, A = sp[i], B = sp[j], n_cells_each = min(lengths(pick[c(sp[i], sp[j])])),
                                                 n_up_in_A = sum(sig$avg_log2FC > 0), n_up_in_B = sum(sig$avg_log2FC < 0))
  }
}
if (!length(summ)) stop("no cluster had enough cells in every species")
s <- bind_rows(summ); write_tsv(s, file.path(od, "summary.tsv")); print(s)
safe_plot({ pd <- tidyr::pivot_longer(s, c(n_up_in_A, n_up_in_B), names_to = "direction", values_to = "n")
  save_plot(ggplot(pd, aes(cluster, n, fill = direction)) + geom_col(position = "dodge") + facet_wrap(~paste(A, "vs", B)) + theme_bw() +
              theme(axis.text.x = element_text(angle = 45, hjust = 1)) + ggtitle("Species-differential genes per cell type (padj<0.05, |log2FC|>1)"),
            file.path(od, "n_de_by_cluster.pdf"), w = 12, h = 6) })
saveRDS(list(significant = rows, summary = s, species = sp, n_per = n_per), file.path(DATA, "17_cross_species_de.rds"))
msg("wrote", file.path(DATA, "17_cross_species_de.rds"))
