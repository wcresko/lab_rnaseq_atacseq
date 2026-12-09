# 06_markers_annotate.R — per-cluster markers; optional cell-type labels.
# (Workshop Modules 03/04. No Azimuth: reference-based annotation doesn't
# exist for non-model species — annotation here is marker-driven and manual.)
#
# In plain words:
#   This step asks which genes distinguish each cluster, so you can decide what
#   cell type each cluster is. On the first pass it writes an annotation log for
#   you to fill in; on the second pass it reads your names back and attaches
#   them to the cells.
#
# In:  ${DATA}/05_integrated.rds (+ optional CELLTYPE_MAP tsv: cluster<TAB>celltype)
# Out: ${DATA}/06_annotated.rds, markers tables + plots in ${OUT}/06_markers/
#
# CELLTYPE_MAP can be the filled-in annotation log (config/annotation_log_template.tsv):
# only its first two columns (cluster, celltype) are used, the rest (markers,
# evidence, who, date) document the decision. A copy of the map used is written
# to ${OUT}/06_markers/annotation_used.tsv. To re-cluster one cell type, see
# tools/subcluster.R.

source("wf_common.R")
od  <- outdir("06_markers")
obj <- readRDS(file.path(DATA, "05_integrated.rds"))
if (DefaultAssay(obj) == "SCT") obj <- PrepSCTFindMarkers(obj)   # NORM_METHOD=sct

# presto (installed from GitHub into the env) makes FindAllMarkers fast.
markers <- FindAllMarkers(obj, only.pos = TRUE, min.pct = 0.25, logfc.threshold = 0.25)
write.table(markers, file.path(od, "markers_all.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

top20 <- markers |> group_by(cluster) |> slice_max(avg_log2FC, n = 20) |> ungroup()
write.table(top20, file.path(od, "markers_top20_per_cluster.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

top5 <- markers |> group_by(cluster) |> slice_max(avg_log2FC, n = 5) |> ungroup()
safe_plot(save_plot(DoHeatmap(subset(obj, downsample = 200), features = top5$gene) + NoLegend(),
          file.path(od, "heatmap_top5_markers.pdf"), w = 14, h = 12))
top3 <- markers |> group_by(cluster) |> slice_max(avg_log2FC, n = 3) |> ungroup()
safe_plot(save_plot(DotPlot(obj, features = unique(top3$gene)) + RotatedAxis(),
          file.path(od, "dotplot_top3_markers.pdf"), w = 16, h = 7))

# Optional annotation assist: curated marker sets (MARKER_SETS_TSV, two
# columns: celltype<TAB>gene, one gene per row — for the fish, zebrafish-
# ortholog sets; see RUN_GUIDE species notes). Each set becomes a module
# score; the per-cluster score matrix is the annotation cheat sheet.
ms_file <- ev("MARKER_SETS_TSV")
if (nzchar(ms_file) && file.exists(ms_file)) {
  ms <- read.delim(ms_file, header = TRUE, stringsAsFactors = FALSE)
  sets <- split(ms[[2]], ms[[1]])
  sets <- lapply(sets, function(g) intersect(g, rownames(obj)))
  sets <- sets[lengths(sets) >= 3]
  if (length(sets) > 0) {
    obj <- AddModuleScore(obj, features = sets, name = "mset_")
    score_cols <- paste0("mset_", seq_along(sets))
    colnames(obj@meta.data)[match(score_cols, colnames(obj@meta.data))] <-
      paste0("score_", names(sets))
    sc <- obj@meta.data |>
      group_by(cluster = Idents(obj)) |>
      summarise(across(starts_with("score_"), mean)) |>
      as.data.frame()
    write.table(sc, file.path(od, "markerset_scores_by_cluster.tsv"),
                sep = "\t", quote = FALSE, row.names = FALSE)
    save_plot(DotPlot(obj, features = paste0("score_", names(sets))) + RotatedAxis(),
              file.path(od, "markerset_scores_dotplot.pdf"), w = 12, h = 7)
    msg("module scores computed for", length(sets), "marker sets")
  } else msg("MARKER_SETS_TSV given but <3 genes/set matched the matrix")
}

# Cell-type labels: on the FIRST pass there is no map — clusters get neutral
# "C0..Cn" labels and everything downstream runs on clusters. After you review
# the marker tables, fill in the annotation log (cluster, celltype, markers,
# evidence, who, date), point CELLTYPE_MAP in config.sh at it, delete this
# step's checkpoint, and rerun.
map_file <- ev("CELLTYPE_MAP")
if (nzchar(map_file) && file.exists(map_file)) {
  cmap <- read.delim(map_file, header = TRUE, stringsAsFactors = FALSE, comment.char = "#")
  cmap <- cmap[!is.na(cmap[[1]]) & nzchar(as.character(cmap[[1]])), ]
  lookup <- setNames(cmap[[2]], as.character(cmap[[1]]))
  obj$celltype <- unname(lookup[as.character(Idents(obj))])
  obj$celltype[is.na(obj$celltype) | obj$celltype == ""] <-
    paste0("C", as.character(Idents(obj))[is.na(obj$celltype) | obj$celltype == ""])
  file.copy(map_file, file.path(od, "annotation_used.tsv"), overwrite = TRUE)
  msg("applied cell-type map:", map_file)
} else {
  obj$celltype <- paste0("C", as.character(Idents(obj)))
  msg("no CELLTYPE_MAP set - using cluster labels C0..Cn as celltype")
  # a pre-filled annotation log to copy, edit and point CELLTYPE_MAP at
  tmpl <- data.frame(cluster = levels(obj), celltype = "",
                     n_cells = as.integer(table(Idents(obj))[levels(obj)]),
                     top_markers = vapply(levels(obj), function(cl)
                       paste(head(top20$gene[top20$cluster == cl], 5), collapse = ","), character(1)),
                     evidence = "", who = "", date = "")
  write_tsv(tmpl, file.path(od, "annotation_log_prefilled.tsv"))
}
save_plot(DimPlot(obj, group.by = "celltype", label = TRUE) + NoLegend(),
          file.path(od, "umap_celltype.pdf"))

saveRDS(obj, file.path(DATA, "06_annotated.rds"))
msg("wrote", file.path(DATA, "06_annotated.rds"))
