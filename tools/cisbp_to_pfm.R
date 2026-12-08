#!/usr/bin/env Rscript
# tools/cisbp_to_pfm.R - build a PFMatrixList of CIS-BP motifs for THIS species
# (ATAC_MOTIF_SOURCE=cisbp in A08).
# Download from cisbp.ccbr.utoronto.ca -> Bulk downloads -> your species (or
# the closest with data: Daphnia pulex for D. lumholtzi; Gasterosteus aculeatus
# exists; otherwise Danio rerio) -> "PWMs" zip. Unzip into ATAC_CISBP_DIR so
# it holds TF_Information.txt and pwms_all_motifs/*.txt.
# Usage: Rscript cisbp_to_pfm.R <ATAC_CISBP_DIR> <SPECIES> [ORTHOLOG_TABLE]
# Output: <ATAC_CISBP_DIR>/cisbp_<SPECIES>.rds
# Motif names become "<TF_Name>_<Motif_ID>"; with an ortholog table, TF_Name
# (a human/other symbol) is mapped to this species' gene id where possible.
suppressPackageStartupMessages({ library(TFBSTools); library(universalmotif) })
args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 2) stop("usage: cisbp_to_pfm.R <cisbp_dir> <species> [ortholog_table]")
d <- args[1]; sp <- args[2]
info <- read.delim(file.path(d, "TF_Information.txt"), stringsAsFactors = FALSE, quote = "")
info <- info[info$Motif_ID != ".", ]
info <- info[!duplicated(info$Motif_ID), ]
if (length(args) >= 3) {
  orth <- read.delim(args[3], stringsAsFactors = FALSE)
  lk <- setNames(orth$gene, toupper(orth$human))
  m <- lk[toupper(info$TF_Name)]; info$TF_Name <- ifelse(is.na(m), info$TF_Name, m)
}
pfms <- list()
for (i in seq_len(nrow(info))) {
  f <- file.path(d, "pwms_all_motifs", paste0(info$Motif_ID[i], ".txt"))
  if (!file.exists(f) || file.size(f) < 50) next
  pwm <- tryCatch(read.delim(f, stringsAsFactors = FALSE), error = function(e) NULL)
  if (is.null(pwm) || nrow(pwm) < 4) next
  mat <- t(as.matrix(pwm[, c("A", "C", "G", "T")]))
  # CIS-BP gives probabilities; convert to integer counts for a PFMatrix
  cnt <- round(mat * 100); storage.mode(cnt) <- "integer"
  nm <- paste0(info$TF_Name[i], "_", info$Motif_ID[i])
  pfms[[nm]] <- PFMatrix(ID = info$Motif_ID[i], name = nm, matrix = cnt,
                         tags = list(status = info$TF_Status[i], family = info$Family_Name[i]))
}
pfml <- do.call(PFMatrixList, pfms)
out <- file.path(d, paste0("cisbp_", sp, ".rds")); saveRDS(pfml, out)
message(length(pfml), " motifs written to ", out, " (direct: ", sum(info$TF_Status == "D"), ", inferred: ", sum(info$TF_Status == "I"), ")")
