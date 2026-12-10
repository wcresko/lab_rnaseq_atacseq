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
#
# Options (config.sh):
#   MARKER_SCORING  modulescore (default) | ucell  (rank-based, robust to depth)
#   MARKER_SPECIFIC_IN / _OUT  the papers' DotPlot rule: a marker is "specific" when
#                   >= 60% of the cluster and <= 10% of other cells express it
#                   (markers_specific.tsv, best_marker_per_cluster.tsv)
#   CONSERVED_MARKERS_BY  a metadata column (species, condition): FindConservedMarkers
#                   per cluster across its levels (markers_conserved_<cluster>.tsv)
#   annotation_suggestions.tsv: for each cluster, the best-scoring marker set, its
#                   score and its margin over the runner-up (a starting point, not a label)
#   ANNOTATION_METHOD  markers (default: the tables above, you name the clusters) |
#                   transfer (Seurat FindTransferAnchors/MapQuery from ANNOTATION_REFERENCE,
#                   an annotated .rds such as the lab's pipefish or stickleback atlas, after
#                   tools/rename_matrix.R when the species differ) | celltypist (a CellTypist
#                   model, CELLTYPIST_MODEL, through reticulate; gene names must match the model)
#                   transfer/celltypist label a cluster automatically when >= ANNOTATION_MIN_FRACTION
#                   of its cells agree; the log still has to be reviewed and signed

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

# ---- specific markers: the 60% / 10% DotPlot rule (Healey 2024) ---------------------
pin <- evn("MARKER_SPECIFIC_IN", 60) / 100; pout <- evn("MARKER_SPECIFIC_OUT", 10) / 100
spec <- markers |> filter(p_val_adj < 0.05, pct.1 >= pin, pct.2 <= pout) |>
  mutate(specificity = pct.1 - pct.2) |> arrange(cluster, desc(specificity), desc(avg_log2FC))
write_tsv(spec, file.path(od, "markers_specific.tsv"))
best <- spec |> group_by(cluster) |> slice_head(n = 3) |>
  summarise(best_markers = paste(gene, collapse = ","), n_specific = n(), .groups = "drop")
all_cl <- data.frame(cluster = levels(obj))
best <- left_join(all_cl, best |> mutate(cluster = as.character(cluster)), by = "cluster")
best$n_specific[is.na(best$n_specific)] <- 0L
best$n_specific <- as.integer(table(factor(spec$cluster, levels = levels(obj)))[best$cluster])
write_tsv(best, file.path(od, "best_marker_per_cluster.tsv"))
msg(nrow(spec), "specific markers (in >=", pin * 100, "%, out <=", pout * 100, "%);",
    sum(best$n_specific == 0), "clusters without one (candidates for merging or sub-states)")
if (nrow(spec)) safe_plot({
  g <- spec |> group_by(cluster) |> slice_head(n = 2) |> pull(gene) |> unique()
  save_plot(DotPlot(obj, features = g) + RotatedAxis() + ggtitle("Specific markers (60/10 rule), top 2 per cluster"),
            file.path(od, "dotplot_specific_markers.pdf"), w = 16, h = 7)
})

top5 <- markers |> group_by(cluster) |> slice_max(avg_log2FC, n = 5) |> ungroup()
safe_plot(save_plot(DoHeatmap(subset(obj, downsample = 200), features = top5$gene) + NoLegend(),
          file.path(od, "heatmap_top5_markers.pdf"), w = 14, h = 12))
top3 <- markers |> group_by(cluster) |> slice_max(avg_log2FC, n = 3) |> ungroup()
safe_plot(save_plot(DotPlot(obj, features = unique(top3$gene)) + RotatedAxis(),
          file.path(od, "dotplot_top3_markers.pdf"), w = 16, h = 7))

# Optional annotation assist: curated marker sets (MARKER_SETS_TSV, two
# columns: celltype<TAB>gene, one gene per row — for the fish, zebrafish-
# ortholog sets; see the species notes on the Steps page). Each set becomes a module
# score; the per-cluster score matrix is the annotation cheat sheet.
ms_file <- ev("MARKER_SETS_TSV")
if (nzchar(ms_file) && file.exists(ms_file)) {
  ms <- read.delim(ms_file, header = TRUE, stringsAsFactors = FALSE)
  sets <- split(ms[[2]], ms[[1]])
  sets <- lapply(sets, function(g) intersect(g, rownames(obj)))
  sets <- sets[lengths(sets) >= 3]
  if (length(sets) > 0) {
    scoring <- tolower(ev("MARKER_SCORING", "modulescore"))
    if (scoring == "ucell" && has_pkg("UCell")) {
      obj <- UCell::AddModuleScore_UCell(obj, features = sets, name = "")
      for (n in names(sets)) { obj@meta.data[[paste0("score_", n)]] <- obj@meta.data[[n]]; obj@meta.data[[n]] <- NULL }
    } else {
      obj <- AddModuleScore(obj, features = sets, name = "mset_")
      score_cols <- paste0("mset_", seq_along(sets))
      colnames(obj@meta.data)[match(score_cols, colnames(obj@meta.data))] <- paste0("score_", names(sets))
    }
    sc <- obj@meta.data |>
      group_by(cluster = Idents(obj)) |>
      summarise(across(starts_with("score_"), mean)) |>
      as.data.frame()
    write.table(sc, file.path(od, "markerset_scores_by_cluster.tsv"),
                sep = "\t", quote = FALSE, row.names = FALSE)
    save_plot(DotPlot(obj, features = paste0("score_", names(sets))) + RotatedAxis(),
              file.path(od, "markerset_scores_dotplot.pdf"), w = 12, h = 7)
    msg(scoring, "scores computed for", length(sets), "marker sets")
    # annotation suggestions: best set per cluster, z-scored across clusters, with its margin
    safe_plot({
      m <- as.matrix(sc[, -1, drop = FALSE]); rownames(m) <- as.character(sc$cluster)
      z <- scale(m); z[is.nan(z)] <- 0
      sug <- bind_rows(lapply(rownames(z), function(cl) {
        o <- order(z[cl, ], decreasing = TRUE)
        data.frame(cluster = cl, suggested = sub("^score_", "", colnames(z)[o[1]]), z_best = round(z[cl, o[1]], 2),
                   runner_up = sub("^score_", "", colnames(z)[o[2]]), margin = round(z[cl, o[1]] - z[cl, o[2]], 2),
                   confidence = ifelse(z[cl, o[1]] > 1 & (z[cl, o[1]] - z[cl, o[2]]) > 0.5, "high", ifelse(z[cl, o[1]] > 0.5, "medium", "low"))) }))
      write_tsv(sug, file.path(od, "annotation_suggestions.tsv")); print(sug)
      msg("annotation_suggestions.tsv: a starting point for the annotation log, not a label")
    })
  } else msg("MARKER_SETS_TSV given but <3 genes/set matched the matrix")
}

# ---- conserved markers across the levels of a grouping (species, condition) -----------
cons_by <- ev("CONSERVED_MARKERS_BY")
if (nzchar(cons_by) && cons_by %in% colnames(obj@meta.data) && length(unique(obj@meta.data[[cons_by]])) > 1) safe_plot({
  rows <- list()
  for (cl in levels(obj)) {
    ok <- all(table(obj@meta.data[[cons_by]][Idents(obj) == cl]) >= 3)
    if (!ok) { msg("conserved markers: cluster", cl, "lacks cells in every", cons_by, "level"); next }
    cm <- tryCatch(FindConservedMarkers(obj, ident.1 = cl, grouping.var = cons_by, only.pos = TRUE, min.pct = 0.25, logfc.threshold = 0.25, verbose = FALSE),
                   error = function(e) NULL)
    if (is.null(cm) || !nrow(cm)) next
    cm <- cbind(cluster = cl, gene = rownames(cm), cm); rows[[cl]] <- head(cm[order(cm$max_pval), ], 50)
    write_tsv(cm, file.path(od, paste0("markers_conserved_", gsub("[^A-Za-z0-9]", "_", cl), ".tsv")))
  }
  if (length(rows)) write_tsv(bind_rows(rows), file.path(od, paste0("markers_conserved_top50_by_", cons_by, ".tsv")))
  msg("conserved markers across", cons_by, "written for", length(rows), "clusters")
})

# ---- stress score per cluster (from 03): a cluster that is 'stress' is an artefact --------
if ("stress_score" %in% colnames(obj@meta.data)) safe_plot({
  ss <- obj@meta.data |> group_by(cluster = Idents(obj)) |> summarise(median_stress = round(median(stress_score), 3), .groups = "drop")
  write_tsv(ss, file.path(od, "stress_score_by_cluster.tsv"))
  hi <- ss$cluster[ss$median_stress > quantile(ss$median_stress, 0.9) & ss$median_stress > 0.2]
  if (length(hi)) msg("high-stress clusters (check before naming them a cell type):", paste(hi, collapse = ", "))
})

# ---- reference-based labels (ANNOTATION_METHOD=transfer | celltypist) ------------------
ann_method <- tolower(ev("ANNOTATION_METHOD", "markers"))
auto_label <- NULL
if (ann_method %in% c("transfer", "celltypist")) safe_plot({
  q <- JoinLayers(obj)
  if (ann_method == "transfer") {
    ref_file <- ev("ANNOTATION_REFERENCE"); rcol <- ev("ANNOTATION_REFERENCE_COL", "celltype")
    if (!file.exists(ref_file)) stop("ANNOTATION_METHOD=transfer needs ANNOTATION_REFERENCE (an annotated .rds)")
    ref <- UpdateSeuratObject(readRDS(ref_file)); if (!rcol %in% colnames(ref@meta.data)) stop("ANNOTATION_REFERENCE has no column ", rcol)
    common <- intersect(rownames(ref), rownames(q))
    if (length(common) < 500) stop("only ", length(common), " gene names shared with the reference: rename the matrix to shared orthologs first (tools/rename_matrix.R)")
    if (!"pca" %in% Reductions(ref)) { ref <- NormalizeData(ref); ref <- FindVariableFeatures(ref); ref <- ScaleData(ref); ref <- RunPCA(ref, verbose = FALSE) }
    nm <- if (DefaultAssay(q) == "SCT") "SCT" else "LogNormalize"
    anchors <- FindTransferAnchors(reference = ref, query = q, normalization.method = nm, reference.reduction = "pca", dims = 1:30)
    q <- MapQuery(anchorset = anchors, query = q, reference = ref, refdata = list(ref_label = rcol), reference.reduction = "pca")
    obj$predicted_label <- q$predicted.ref_label; obj$predicted_score <- q$predicted.ref_label.score
    msg("reference mapping from", basename(ref_file), "(", rcol, "):", length(unique(obj$predicted_label)), "labels")
  } else {
    ct <- reticulate::import("celltypist"); scp <- reticulate::import("scanpy"); ad <- reticulate::import("anndata")
    adata <- ad$AnnData(X = Matrix::t(LayerData(q, layer = "counts")))
    adata$obs_names <- colnames(q); adata$var_names <- rownames(q)
    scp$pp$normalize_total(adata, target_sum = 1e4); scp$pp$log1p(adata)
    model <- ev("CELLTYPIST_MODEL"); if (!nzchar(model)) stop("ANNOTATION_METHOD=celltypist needs CELLTYPIST_MODEL (a model name or .pkl)")
    pred <- ct$annotate(adata, model = model, majority_voting = TRUE)
    pl <- reticulate::py_to_r(pred$predicted_labels); pm <- as.matrix(reticulate::py_to_r(pred$probability_matrix))
    obj$predicted_label <- as.character(pl$majority_voting); obj$predicted_score <- apply(pm, 1, max)
    msg("CellTypist", model, ":", length(unique(obj$predicted_label)), "labels")
  }
  # cluster-level summary: the majority label, how much of the cluster agrees, the median score
  mf <- evn("ANNOTATION_MIN_FRACTION", 0.5)
  rm_rows <- bind_rows(lapply(levels(obj), function(cl) {
    i <- Idents(obj) == cl; tb <- sort(table(obj$predicted_label[i]), decreasing = TRUE)
    data.frame(cluster = cl, n_cells = sum(i), label = names(tb)[1], fraction = round(tb[1] / sum(i), 3),
               runner_up = if (length(tb) > 1) names(tb)[2] else "", median_score = round(median(obj$predicted_score[i]), 3)) }))
  rm_rows$auto_label <- ifelse(rm_rows$fraction >= mf & rm_rows$median_score >= 0.5, rm_rows$label, NA)
  write_tsv(rm_rows, file.path(od, "reference_mapping_by_cluster.tsv")); print(rm_rows)
  write_tsv(data.frame(cell = colnames(obj), cluster = as.character(Idents(obj)), predicted_label = obj$predicted_label, score = round(obj$predicted_score, 3)),
            file.path(od, "reference_mapping_per_cell.tsv"))
  save_plot(DimPlot(obj, group.by = "predicted_label", label = TRUE, repel = TRUE) + NoLegend() + ggtitle(paste("labels by", ann_method)),
            file.path(od, "umap_predicted_label.pdf"))
  save_plot(VlnPlot(obj, "predicted_score", pt.size = 0) + geom_hline(yintercept = 0.5, linetype = 2) + NoLegend() +
              ggtitle("Mapping score per cluster (low = this cluster has no counterpart in the reference)"),
            file.path(od, "mapping_score_by_cluster.pdf"), w = 12, h = 5)
  auto_label <- setNames(rm_rows$auto_label, rm_rows$cluster)
  msg(sum(!is.na(auto_label)), "of", length(auto_label), "clusters labelled automatically (fraction >=", mf, "); the rest stay C<n> until you name them")
})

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
} else if (!is.null(auto_label) && any(!is.na(auto_label))) {
  lab <- auto_label[as.character(Idents(obj))]
  obj$celltype <- ifelse(is.na(lab), paste0("C", as.character(Idents(obj))), lab)
  write_tsv(data.frame(cluster = names(auto_label), celltype = ifelse(is.na(auto_label), paste0("C", names(auto_label)), auto_label),
                       source = ann_method), file.path(od, "annotation_used.tsv"))
  msg("no CELLTYPE_MAP: cell types from", ann_method, "for the clusters that passed; review annotation_log_prefilled.tsv and sign it")
} else {
  obj$celltype <- paste0("C", as.character(Idents(obj)))
  msg("no CELLTYPE_MAP set - using cluster labels C0..Cn as celltype")
}
if (!nzchar(map_file) || !file.exists(map_file)) {
  # a pre-filled annotation log to copy, edit and point CELLTYPE_MAP at
  tmpl <- data.frame(cluster = levels(obj), celltype = "",
                     n_cells = as.integer(table(Idents(obj))[levels(obj)]),
                     top_markers = vapply(levels(obj), function(cl)
                       paste(head(top20$gene[top20$cluster == cl], 5), collapse = ","), character(1)),
                     specific_markers = best$best_markers[match(levels(obj), best$cluster)],
                     suggested = if (file.exists(file.path(od, "annotation_suggestions.tsv"))) {
                       sg <- read.delim(file.path(od, "annotation_suggestions.tsv")); paste0(sg$suggested, " (", sg$confidence, ")")[match(levels(obj), as.character(sg$cluster))] } else "",
                     reference_label = if (!is.null(auto_label)) ifelse(is.na(auto_label[levels(obj)]), "", auto_label[levels(obj)]) else "",
                     evidence = "", who = "", date = "")
  write_tsv(tmpl, file.path(od, "annotation_log_prefilled.tsv"))
}
save_plot(DimPlot(obj, group.by = "celltype", label = TRUE) + NoLegend(),
          file.path(od, "umap_celltype.pdf"))

saveRDS(obj, file.path(DATA, "06_annotated.rds"))
msg("wrote", file.path(DATA, "06_annotated.rds"))
