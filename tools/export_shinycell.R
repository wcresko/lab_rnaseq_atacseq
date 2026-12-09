#!/usr/bin/env Rscript
# tools/export_shinycell.R - package the annotated object as a ShinyCell app so
# collaborators can browse genes/UMAPs without R (SHINYCELL=1 in config.sh, or
# run by hand). Install once: remotes::install_github("SGDDNB/ShinyCell")
# Usage (from scripts/): Rscript ../tools/export_shinycell.R [title]
# Out: ${ANALYSIS}/shinycell/  -> run with  R -e "shiny::runApp('shinycell')"
#      or copy the folder to a shiny server.
source("wf_common.R")
if (!has_pkg("ShinyCell")) stop("ShinyCell not installed: remotes::install_github('SGDDNB/ShinyCell')")
library(ShinyCell)
args <- commandArgs(trailingOnly = TRUE)
title <- if (length(args)) args[1] else paste(ev("SPECIES"), "scRNA-seq")
obj <- readRDS(file.path(DATA, "06_annotated.rds"))
DefaultAssay(obj) <- "RNA"
conf <- createConfig(obj)
conf <- modMetaName(conf, meta.to.mod = c("sample", "condition", "celltype"),
                    new.name = c("Sample", "Condition", "Cell type"))
conf <- modDefault(conf, "Cell type", "Condition")
od <- file.path(ANALYSIS, "shinycell"); dir.create(od, showWarnings = FALSE, recursive = TRUE)
makeShinyApp(obj, conf, gene.mapping = TRUE, shiny.title = title, shiny.dir = od,
             default.gene1 = VariableFeatures(obj)[1], default.gene2 = VariableFeatures(obj)[2])
msg("ShinyCell app written to", od)
