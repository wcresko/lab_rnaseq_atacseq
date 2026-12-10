# 18_grn.R - Pando gene regulatory network from a 10x Multiome object (GRN_METHOD=pando)
#
# In plain words:
#   With RNA and ATAC from the same nuclei (J02), Pando asks, for every gene,
#   which nearby accessible regions and which TF motifs in them explain its
#   expression across cells. The fitted coefficients are the network; modules
#   group the targets of each TF. Needs the Pando package (GitHub quadbio/Pando)
#   in R_ENV and the motif settings of A08 (ATAC_MOTIF_SOURCE, ATAC_JASPAR_TAXGROUP).
#
# In:  GRN_OBJECT (default ${ATAC_DATA}/J02_multiome.rds; RNA assay + peaks assay,
#      celltype column), GENOME_GTF, BSgenome of the species when available
# Out: ${OUT}/18_grn/{coefficients.tsv, modules.tsv, regulon_activity_by_celltype.tsv}

source("wf_common.R")
od <- outdir("18_grn")
if (!has_pkg("Pando")) stop("GRN_METHOD=pando needs the Pando package: Rscript -e 'remotes::install_github(\"quadbio/Pando\")' inside R_ENV")
suppressPackageStartupMessages({ library(Pando); library(Signac); library(TFBSTools) })
obj_file <- ev("GRN_OBJECT", file.path(ev("ATAC_DATA", file.path(WORK, "analysis", "atac", "data")), "J02_multiome.rds"))
if (!file.exists(obj_file)) stop("GRN_OBJECT not found: ", obj_file, " (run the Multiome join J02 first, or use GRN_METHOD=scenic)")
obj <- readRDS(obj_file)
peaks_assay <- intersect(c("peaks", "ATAC", "macs3"), Assays(obj))[1]
if (is.na(peaks_assay)) stop("no peaks assay in ", obj_file)
max_cells <- evn("GRN_MAX_CELLS", 20000)
if (ncol(obj) > max_cells) { set.seed(SEED); obj <- obj[, sample(colnames(obj), max_cells)]; msg("subsampled to", max_cells, "cells (GRN_MAX_CELLS)") }

# motifs, as in A08
if (tolower(ev("ATAC_MOTIF_SOURCE", "jaspar")) == "cisbp") {
  pfm <- readRDS(file.path(ev("ATAC_CISBP_DIR"), paste0("cisbp_", ev("SPECIES"), ".rds")))
} else {
  suppressPackageStartupMessages(library(JASPAR2020))
  pfm <- getMatrixSet(JASPAR2020, opts = list(collection = "CORE", tax_group = ev("ATAC_JASPAR_TAXGROUP", "vertebrates"), all_versions = FALSE))
}
motif_tfs <- data.frame(motif = names(pfm), tf = toupper(vapply(pfm, function(m) name(m), character(1))))
# TFs are matched to genes by upper-cased symbol; for fish the ortholog table gives the local name
ortho <- read_orthologs()
if (!is.null(ortho)) {
  sym <- toupper(ortho[[2]]); hit <- match(motif_tfs$tf, sym)
  motif_tfs$tf <- ifelse(is.na(hit), motif_tfs$tf, ortho[[1]][hit])
}
motif_tfs <- motif_tfs[motif_tfs$tf %in% rownames(obj[["RNA"]]), ]
msg(nrow(motif_tfs), "motif-TF pairs with the TF in the RNA matrix")

# genome sequence for motif scanning: a BSgenome package named in GRN_BSGENOME, else the FASTA
genome <- NULL
bsg <- ev("GRN_BSGENOME")
if (nzchar(bsg) && has_pkg(bsg)) genome <- get(bsg, envir = asNamespace(bsg)) else {
  suppressPackageStartupMessages(library(Biostrings)); genome <- readDNAStringSet(ev("GENOME_FASTA"))
  names(genome) <- sub(" .*", "", names(genome))
}
DefaultAssay(obj) <- "RNA"
obj <- initiate_grn(obj, rna_assay = "RNA", peak_assay = peaks_assay)
obj <- find_motifs(obj, pfm = pfm[motif_tfs$motif], motif_tfs = motif_tfs, genome = genome)
obj <- infer_grn(obj, peak_to_gene_method = "Signac", method = "glm", parallel = FALSE,
                 genes = head(VariableFeatures(FindVariableFeatures(obj, nfeatures = evn("GRN_N_GENES", 3000))), evn("GRN_N_GENES", 3000)))
cf <- coef(obj)
write_tsv(as.data.frame(cf), file.path(od, "coefficients.tsv"))
obj <- find_modules(obj, p_thresh = ALPHA, rsq_thresh = 0.05, nvar_thresh = 2, min_genes_per_module = 3)
mods <- NetworkModules(obj)@meta
write_tsv(as.data.frame(mods), file.path(od, "modules.tsv"))
msg(nrow(mods), "TF modules")
# regulon activity: mean scaled expression of each module's targets per cell type
safe_plot({
  tg <- split(mods$target, mods$tf); tg <- tg[lengths(tg) >= 3]
  obj <- AddModuleScore(obj, features = tg, name = "pando_")
  sc <- obj@meta.data[, grep("^pando_", colnames(obj@meta.data)), drop = FALSE]; colnames(sc) <- names(tg)
  ct <- if ("celltype" %in% colnames(obj@meta.data)) obj$celltype else as.character(Idents(obj))
  act <- aggregate(sc, by = list(celltype = ct), FUN = mean)
  write_tsv(act, file.path(od, "regulon_activity_by_celltype.tsv"))
  save_plot(ggplot(tidyr::pivot_longer(act, -celltype, names_to = "tf", values_to = "score"), aes(tf, celltype, fill = score)) + geom_tile() +
              scale_fill_gradient2() + theme_bw() + theme(axis.text.x = element_text(angle = 90, hjust = 1, size = 6)) + ggtitle("Pando TF module activity by cell type"),
            file.path(od, "regulon_activity_heatmap.pdf"), w = 14, h = 8)
})
saveRDS(obj, file.path(DATA, "18_grn.rds"))
msg("wrote", file.path(od, "regulon_activity_by_celltype.tsv"))
