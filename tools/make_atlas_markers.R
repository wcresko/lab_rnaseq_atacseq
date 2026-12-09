# tools/make_atlas_markers.R - a MARKER_SETS_TSV for this species from a public
# atlas marker table, mapped through orthologs.
#
# In plain words:
#   Annotation of a non-model species leans on markers known in a model
#   species: zebrafish for the fishes (ZFIN, Daniocell, the zebrafish embryo
#   atlases), Drosophila for Daphnia (Fly Cell Atlas), human/mouse (PanglaoDB,
#   CellMarker 2.0) as a last resort. This tool takes any table of
#   celltype<TAB>gene in the model species and writes the same table in this
#   species' ids through ORTHOLOG_TABLE, keeping sets with >= MIN genes.
#
# Usage:
#   Rscript tools/make_atlas_markers.R <atlas_markers.tsv> <ortholog column> [out.tsv] [min_genes]
#   e.g. Rscript tools/make_atlas_markers.R daniocell_markers.tsv zebrafish
#   The atlas table: header with at least `celltype` and `gene` columns (extra
#   columns ignored). The ortholog column is a column name of ORTHOLOG_TABLE
#   (human, zebrafish, drosophila, ...) with the model species' gene symbols.
# Out: ${LAB_SHARED}/markers/${SPECIES}/<atlas>_markers.tsv by default;
#   set MARKER_SETS_TSV to it. Also writes <out>.coverage.tsv (genes mapped per set).
setwd(file.path(dirname(sub("--file=", "", grep("--file=", commandArgs(), value = TRUE))), "..", "scripts"))
source("wf_common.R")
a <- commandArgs(trailingOnly = TRUE)
if (length(a) < 2) stop("usage: make_atlas_markers.R <atlas_markers.tsv> <ortholog column> [out.tsv] [min_genes]")
atlas <- read.delim(a[1], stringsAsFactors = FALSE); names(atlas) <- tolower(names(atlas))
if (!all(c("celltype", "gene") %in% names(atlas))) stop("atlas table needs `celltype` and `gene` columns")
ortho <- read_orthologs(); if (is.null(ortho)) stop("set ORTHOLOG_TABLE first")
col <- a[2]; if (!col %in% names(ortho)) stop("ORTHOLOG_TABLE has no column '", col, "' (has: ", paste(names(ortho), collapse = ", "), ")")
min_genes <- if (length(a) >= 4) as.integer(a[4]) else 3
key <- toupper(ortho[[col]]); 
m <- atlas |> mutate(model_gene = toupper(gene)) |> inner_join(data.frame(model_gene = key, gene_here = ortho$gene), by = "model_gene", relationship = "many-to-many") |>
  filter(!is.na(gene_here), nzchar(gene_here)) |> distinct(celltype, gene = gene_here)
cov <- atlas |> group_by(celltype) |> summarise(atlas_genes = n_distinct(gene), .groups = "drop") |>
  left_join(m |> group_by(celltype) |> summarise(mapped = n(), .groups = "drop"), by = "celltype") |> mutate(mapped = ifelse(is.na(mapped), 0L, mapped))
keep <- cov$celltype[cov$mapped >= min_genes]; m <- m[m$celltype %in% keep, ]
out <- if (length(a) >= 3) a[3] else { d <- file.path(ev("LAB_SHARED", file.path(WORK, "ref")), "markers", ev("SPECIES")); dir.create(d, recursive = TRUE, showWarnings = FALSE)
  file.path(d, paste0(sub("\\.[^.]+$", "", basename(a[1])), "_", ev("SPECIES"), ".tsv")) }
write_tsv(m, out); write_tsv(cov, paste0(sub("\\.tsv$", "", out), ".coverage.tsv"))
msg(length(keep), "of", nrow(cov), "cell types kept (>=", min_genes, "genes mapped);", nrow(m), "rows ->", out)
msg("set in config.sh (or the preset):  export MARKER_SETS_TSV=", out)
