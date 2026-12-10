#!/usr/bin/env Rscript
# tools/make_ortholog_table.R - build the species ortholog table used by
# cell-cycle scoring (tools/make_cc_genes.R), LIANA (15) and CIS-BP motifs.
#
# Output: ORTHOLOG_TABLE (config.sh), TSV with columns
#   gene        gene id as it appears in the Cell Ranger matrix (this species)
#   human       1:1 human ortholog symbol, or NA
#   zebrafish   (OrthoFinder mode only, if a zebrafish proteome was included)
#   source      eggnog | orthofinder
#   evidence    eggNOG: seed ortholog + evalue; OrthoFinder: orthogroup
#
# Three modes:
#   genespace   from a GENESPACE run (synteny-aware orthologs; Healey 2026):
#               the pangenome / syntenic orthogroups table. Keeps 1:1(:1) rows
#               across every genome listed; best for cross-species work among
#               our fishes + zebrafish. Columns named by the genome ids used in
#               GENESPACE (e.g. pipefish, stickleback, zebrafish, human).
#   eggnog      from the step-13 emapper annotations: Preferred_name is the
#               best-hit gene symbol, usually the human/vertebrate name. Fast,
#               always available after 13, but not strictly 1:1.
#   orthofinder from an OrthoFinder run (Orthologues/ folder) that included the
#               human (and optionally zebrafish) proteome. Slower, better.
#
# Usage:
#   Rscript make_ortholog_table.R eggnog  <prefix>.emapper.annotations  out.tsv
#   Rscript make_ortholog_table.R orthofinder <Orthologues/Orthologues_<species>/> out.tsv
#               [--human-name Homo_sapiens] [--zebrafish-name Danio_rerio]
#   Rscript make_ortholog_table.R genespace <results/syntenicHits_or_pangenome.txt.gz> out.tsv
#               --species <this genome id in GENESPACE> [--genomes zebrafish,stickleback,human]
#     GENESPACE (Lovell 2022) runs from R: see guides/tools#orthologs for the
#     init_genespace()/run_genespace() recipe; its pangenome table has one row
#     per syntenic orthogroup and one column per genome with gene ids
#     (comma-separated when not 1:1).
# Gene ids: if the Cell Ranger matrix uses gene ids that differ from protein
# ids (e.g. gene-XXX vs XXX-RA), pass --strip-suffix '-R[A-Z]$' to map them.
suppressPackageStartupMessages(library(dplyr))
args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 3) stop("usage: make_ortholog_table.R <eggnog|orthofinder> <input> <out.tsv> [options]")
mode <- args[1]; input <- args[2]; out <- args[3]
opt <- function(flag, default) { i <- match(flag, args); if (is.na(i)) default else args[i + 1] }
strip <- opt("--strip-suffix", "")
clean <- function(x) if (nzchar(strip)) sub(strip, "", x) else x

if (mode == "eggnog") {
  a <- read.delim(input, comment.char = "#", header = FALSE, stringsAsFactors = FALSE, quote = "")
  hdr <- grep("^#query", readLines(input, n = 10), value = TRUE)
  cols <- strsplit(sub("^#", "", hdr), "\t")[[1]]; names(a) <- cols[seq_len(ncol(a))]
  tab <- a |> transmute(gene = clean(query),
                        human = ifelse(Preferred_name %in% c("-", ""), NA, toupper(Preferred_name)),
                        source = "eggnog",
                        evidence = paste0(seed_ortholog, ";evalue=", evalue)) |>
    group_by(gene) |> slice(1) |> ungroup()
  # eggNOG names are not guaranteed unique per human gene: flag many-to-one
  dup <- tab$human[duplicated(tab$human) & !is.na(tab$human)]
  tab$one_to_one <- !(tab$human %in% dup)
  message(nrow(tab), " genes; ", sum(!is.na(tab$human)), " with a name; ",
          sum(tab$one_to_one & !is.na(tab$human)), " unique (1:1 by name)")
} else if (mode == "orthofinder") {
  hs <- opt("--human-name", "Homo_sapiens"); dr <- opt("--zebrafish-name", "Danio_rerio")
  files <- list.files(input, pattern = "__v__", full.names = TRUE)
  read_pairs <- function(f) {
    d <- read.delim(f, stringsAsFactors = FALSE, check.names = FALSE)
    # columns: Orthogroup, <species>, <other>; 1:1 rows have no comma
    sp <- names(d)[2]; ot <- names(d)[3]
    d |> filter(!grepl(",", .data[[sp]]), !grepl(",", .data[[ot]])) |>
      transmute(gene = clean(.data[[sp]]), other = .data[[ot]], og = Orthogroup, partner = ot)
  }
  pairs <- bind_rows(lapply(files, read_pairs))
  human <- pairs |> filter(grepl(hs, partner)) |> transmute(gene, human = other, og)
  tab <- human |> mutate(source = "orthofinder", evidence = og, one_to_one = TRUE) |> select(-og)
  zf <- pairs |> filter(grepl(dr, partner)) |> transmute(gene, zebrafish = other)
  if (nrow(zf)) tab <- left_join(tab, zf, by = "gene")
  message(nrow(tab), " 1:1 human orthologs from OrthoFinder")
} else if (mode == "genespace") {
  me <- opt("--species", ""); if (!nzchar(me)) stop("--species <genome id> is required in genespace mode")
  d <- read.delim(input, stringsAsFactors = FALSE, check.names = FALSE)
  if (!me %in% names(d)) stop("column '", me, "' not in the GENESPACE table (has: ", paste(names(d), collapse = ", "), ")")
  genomes <- opt("--genomes", ""); others <- if (nzchar(genomes)) strsplit(genomes, ",")[[1]] else setdiff(names(d)[sapply(d, is.character)], c(me, "og", "pgID", "pgChr", "pgOrd", "interpChr", "interpOrd", "repGene", "flag"))
  others <- intersect(others, names(d))
  one <- function(x) !is.na(x) & nzchar(x) & !grepl(",", x) & x != "NA"
  keep <- one(d[[me]]) & Reduce(`&`, lapply(others, function(o) one(d[[o]]) | is.na(d[[o]]) | d[[o]] == ""))
  tab <- data.frame(gene = clean(d[[me]][keep]), stringsAsFactors = FALSE)
  for (o in others) tab[[o]] <- ifelse(nzchar(d[[o]][keep]) & d[[o]][keep] != "NA", d[[o]][keep], NA)
  if (!"human" %in% names(tab) && "Homo_sapiens" %in% names(tab)) tab$human <- tab$Homo_sapiens
  if (!"human" %in% names(tab)) tab$human <- NA
  tab$source <- "genespace"; tab$evidence <- if ("og" %in% names(d)) d$og[keep] else if ("pgID" %in% names(d)) d$pgID[keep] else NA
  tab$one_to_one <- !duplicated(tab$gene) & !duplicated(tab$gene, fromLast = TRUE)
  for (o in others) tab$one_to_one <- tab$one_to_one & (is.na(tab[[o]]) | !(duplicated(tab[[o]]) | duplicated(tab[[o]], fromLast = TRUE)))
  tab <- tab[!duplicated(tab$gene), ]
  message(nrow(tab), " genes with syntenic orthologs; ", sum(tab$one_to_one), " strictly 1:1 across ", paste(others, collapse = "/"))
} else stop("mode must be eggnog, orthofinder or genespace")

dir.create(dirname(out), showWarnings = FALSE, recursive = TRUE)
write.table(tab, out, sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
message("wrote ", out)
