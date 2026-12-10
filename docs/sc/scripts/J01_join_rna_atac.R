# J01_join_rna_atac.R — optional join: transfer cell-type labels from the
# annotated RNA object (RNA step 06) onto ATAC cells, using ATAC gene activity
# as the bridge (workshop Module 13). Use when RNA and ATAC come from the same
# tissue/conditions (separate libraries or multiome). Labels are predictions;
# check prediction.score.max before trusting them.
#
# In plain words:
#   Gives ATAC nuclei the cell-type names already decided on the RNA side, by
#   matching ATAC gene activity to RNA expression. Each nucleus gets a label and
#   a confidence score.
#
# In:  ${JOIN_RNA_OBJECT} (default ${DATA}/06_annotated.rds), ${ATAC_DATA}/A06_annotated.rds
# Out: ${ATAC_DATA}/J01_joined.rds, ${ATAC_OUT}/J01_join/

source("wf_common.R"); source("wf_atac.R")
od   <- outdir("J01_join")
rna_path <- ev("JOIN_RNA_OBJECT")
if (!file.exists(rna_path)) stop("JOIN_RNA_OBJECT not found: ", rna_path, " - run RNA steps 03-06 first or set it in config.sh")
rna  <- readRDS(rna_path)
atac <- readRDS(file.path(DATA, "A06_annotated.rds"))
n_lsi <- as.integer(ev("ATAC_N_LSI", "30"))

DefaultAssay(rna) <- "RNA"
if (length(VariableFeatures(rna)) == 0) rna <- FindVariableFeatures(rna, nfeatures = 2000)
DefaultAssay(atac) <- "ACTIVITY"
feats <- intersect(VariableFeatures(rna), rownames(atac))
msg(length(feats), "shared variable genes between RNA and ATAC gene activity")
if (length(feats) < 200) stop("fewer than 200 shared genes - do RNA and ATAC use the same gene names (same GTF)?")

anchors <- FindTransferAnchors(reference = rna, query = atac, features = feats,
                               reference.assay = "RNA", query.assay = "ACTIVITY",
                               reduction = "cca")
pred <- TransferData(anchorset = anchors, refdata = rna$celltype,
                     weight.reduction = atac[["lsi"]], dims = 2:n_lsi)
atac <- AddMetaData(atac, pred)
atac$rna_label <- atac$predicted.id
atac$rna_label_confident <- atac$prediction.score.max >= 0.5

tab <- as.data.frame.matrix(table(atac_cluster = atac$celltype, rna_label = atac$predicted.id))
write.table(cbind(atac_cluster = rownames(tab), tab), file.path(od, "atac_cluster_vs_rna_label.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
write.table(data.frame(cell = colnames(atac), atac_cluster = atac$celltype,
                       rna_label = atac$predicted.id, score = atac$prediction.score.max),
            file.path(od, "per_cell_predictions.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
msg(round(100 * mean(atac$rna_label_confident), 1), "% of ATAC cells have prediction score >= 0.5")

safe_plot(save_plot(DimPlot(atac, group.by = "celltype", label = TRUE) + ggtitle("ATAC clusters"),
                    file.path(od, "umap_atac_clusters.pdf"), w = 8, h = 6))
safe_plot(save_plot(DimPlot(atac, group.by = "predicted.id", label = TRUE) + ggtitle("Label transferred from RNA"),
                    file.path(od, "umap_rna_label.pdf"), w = 8, h = 6))
safe_plot(save_plot(VlnPlot(atac, "prediction.score.max", group.by = "celltype", pt.size = 0) +
                      geom_hline(yintercept = 0.5, linetype = 2),
                    file.path(od, "prediction_score_by_cluster.pdf"), w = 10, h = 5))

saveRDS(atac, file.path(DATA, "J01_joined.rds"))
msg("wrote", file.path(DATA, "J01_joined.rds"))
