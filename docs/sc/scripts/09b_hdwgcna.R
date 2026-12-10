# 09b_hdwgcna.R — single-cell co-expression modules with hdWGCNA (metacells),
# the within-cell-type complement of 09_wgcna.R (sample-level pseudobulk).
#
# In plain words:
#   The single-cell version of step 09: co-expression modules built within each
#   cell type from pooled groups of similar cells (metacells), so modules
#   reflect regulation inside a cell type rather than differences between cell
#   types.
#
# Optional: runs from run_R_steps.sbatch when HDWGCNA=1 and the hdWGCNA package
# is installed (GitHub: smorabit/hdWGCNA; see envs/environment_r.yml header).
# In:  ${DATA}/06_annotated.rds   Out: ${DATA}/09b_hdwgcna.rds, ${OUT}/09b_hdwgcna/
#
# hdWGCNA builds "metacells" (k nearest neighbours pooled within cell type and
# sample) so correlations are computed across hundreds of metacells instead of
# 4-8 samples. Modules are found per cell type (HDWGCNA_GROUPS, default: all
# cell types with >= HDWGCNA_MIN_CELLS cells). Morabito et al. 2023.

source("wf_common.R")
if (!has_pkg("hdWGCNA")) quit(save = "no")
suppressPackageStartupMessages({ library(hdWGCNA); library(WGCNA) })
od  <- outdir("09b_hdwgcna")
obj <- readRDS(file.path(DATA, "06_annotated.rds"))
min_cells <- evn("HDWGCNA_MIN_CELLS", 500)
groups <- ev("HDWGCNA_GROUPS")
allowWGCNAThreads(nThreads = max(1, as.integer(ev("SLURM_CPUS_PER_TASK", "4"))))

if (DefaultAssay(obj) == "SCT") DefaultAssay(obj) <- "RNA"
ct_sizes <- table(obj$celltype)
use_ct <- if (nzchar(groups)) strsplit(groups, ",")[[1]] else names(ct_sizes)[ct_sizes >= min_cells]
use_ct <- intersect(use_ct, names(ct_sizes))
msg("hdWGCNA on cell types:", paste(use_ct, collapse = ", "))
if (!length(use_ct)) { msg("no cell type has >=", min_cells, "cells - nothing to do"); quit(save = "no") }

results <- list()
for (ct in use_ct) {
  res <- tryCatch({
    msg("hdWGCNA:", ct)
    sub <- subset(obj, celltype == ct)
    sub <- SetupForWGCNA(sub, gene_select = "fraction", fraction = 0.05, wgcna_name = ct)
    sub <- MetacellsByGroups(sub, group.by = c("celltype", "sample"), reduction = "harmony",
                             k = 25, max_shared = 10, ident.group = "celltype",
                             min_cells = 50)
    sub <- NormalizeMetacells(sub)
    sub <- SetDatExpr(sub, group_name = ct, group.by = "celltype", assay = "RNA", layer = "data")
    sub <- TestSoftPowers(sub, networkType = "signed")
    pt  <- GetPowerTable(sub)
    power <- pt$Power[which(pt$SFT.R.sq >= 0.8)[1]]
    if (is.na(power)) { power <- 12; msg(ct, ": no power reached R^2=0.8; using 12") }
    sub <- ConstructNetwork(sub, soft_power = power, tom_name = gsub("[^A-Za-z0-9]", "_", ct),
                            tom_outdir = file.path(od, "TOM"), overwrite_tom = TRUE)
    sub <- ModuleEigengenes(sub, group.by.vars = "sample")
    sub <- ModuleConnectivity(sub, group.by = "celltype", group_name = ct)
    mods <- GetModules(sub); hubs <- GetHubGenes(sub, n_hubs = 10)
    tag <- gsub("[^A-Za-z0-9]", "_", ct)
    write_tsv(mods[, c("gene_name", "module", "color")], file.path(od, paste0("modules_", tag, ".tsv")))
    write_tsv(hubs, file.path(od, paste0("hub_genes_", tag, ".tsv")))
    # module eigengene vs condition, with samples as the unit (not cells)
    MEs <- GetMEs(sub, harmonized = TRUE)
    me_s <- aggregate(MEs, by = list(sample = sub$sample), FUN = mean)
    write_tsv(me_s, file.path(od, paste0("module_eigengenes_by_sample_", tag, ".tsv")))
    safe_plot({
      pdf(file.path(od, paste0("dendrogram_", tag, ".pdf")), width = 9, height = 5)
      PlotDendrogram(sub, main = paste(ct, "hdWGCNA dendrogram")); dev.off()
    })
    list(power = power, modules = mods, hubs = hubs)
  }, error = function(e) { msg("hdWGCNA FAILED for", ct, ":", conditionMessage(e)); NULL })
  if (!is.null(res)) results[[ct]] <- res
}

saveRDS(results, file.path(DATA, "09b_hdwgcna.rds"))
msg("wrote", file.path(DATA, "09b_hdwgcna.rds"), "(", length(results), "cell types )")
