# 09_wgcna.R — co-expression modules on sample-level pseudobulk. (Module 14.)
#
# In plain words:
#   Finds groups of genes whose expression rises and falls together across
#   samples (modules) and asks whether any module tracks condition. With few
#   samples this is exploratory: a way to generate hypotheses, not to test them.
#
# NOTE: WGCNA wants many samples; with <8 pseudobulk samples treat module-trait
# correlations as exploratory. (With one lane of 4 samples this is a sketch,
# not an inference — see RUN_GUIDE "Species & design notes".)
# In:  ${DATA}/07_dds.rds   Out: ${DATA}/09_wgcna.rds, ${OUT}/09_wgcna/

source("wf_common.R")
suppressPackageStartupMessages(library(WGCNA))
od <- outdir("09_wgcna")
pb <- readRDS(file.path(DATA, "07_dds.rds"))
vst <- pb$vst_all; coldata <- pb$coldata
options(stringsAsFactors = FALSE); allowWGCNAThreads()

# top variable genes, samples x genes
nv  <- min(5000, nrow(vst))
sel <- order(apply(vst, 1, var), decreasing = TRUE)[seq_len(nv)]
datExpr <- t(vst[sel, ])
gsg <- goodSamplesGenes(datExpr, verbose = 0)
datExpr <- datExpr[gsg$goodSamples, gsg$goodGenes]
msg(nrow(datExpr), "samples x", ncol(datExpr), "genes into WGCNA")

powers <- c(1:10, seq(12, 20, 2))
sft <- pickSoftThreshold(datExpr, powerVector = powers, networkType = "signed",
                         verbose = 0)
pdf(file.path(od, "soft_threshold.pdf"), width = 9, height = 5)
par(mfrow = c(1, 2))
plot(sft$fitIndices$Power, -sign(sft$fitIndices$slope) * sft$fitIndices$SFT.R.sq,
     type = "b", xlab = "Soft threshold (power)", ylab = "Signed R^2")
abline(h = 0.8, col = "red")
plot(sft$fitIndices$Power, sft$fitIndices$mean.k., type = "b",
     xlab = "Soft threshold (power)", ylab = "Mean connectivity")
dev.off()
power <- sft$powerEstimate
if (is.na(power)) { power <- 12; msg("no power reached R^2=0.8; using fallback 12") }
msg("soft-threshold power:", power)

net <- blockwiseModules(datExpr, power = power, networkType = "signed",
                        TOMType = "signed", minModuleSize = 30,
                        mergeCutHeight = 0.25, numericLabels = TRUE,
                        maxBlockSize = 6000, verbose = 0)
mods <- data.frame(gene = colnames(datExpr),
                   module = paste0("M", net$colors))
write.table(mods, file.path(od, "gene_modules.tsv"), sep = "\t",
            quote = FALSE, row.names = FALSE)
msg(length(unique(net$colors)) - 1, "modules (plus unassigned M0)")

# module-trait: module eigengenes vs condition (binarized)
MEs <- orderMEs(net$MEs)
trait <- as.numeric(factor(coldata[rownames(datExpr), "condition"])) - 1   # works for factor or character
cor_mt <- cor(MEs, trait, use = "p")
p_mt   <- corPvalueStudent(cor_mt, nrow(datExpr))
mt <- data.frame(module = rownames(cor_mt), cor_condition = cor_mt[, 1],
                 p = p_mt[, 1])
write.table(mt[order(mt$p), ], file.path(od, "module_trait.tsv"), sep = "\t",
            quote = FALSE, row.names = FALSE)
pdf(file.path(od, "module_trait_heatmap.pdf"), width = 5,
    height = max(4, 0.3 * nrow(cor_mt)))
labeledHeatmap(Matrix = cor_mt, xLabels = "condition", yLabels = rownames(cor_mt),
               colorLabels = FALSE, colors = blueWhiteRed(50),
               textMatrix = paste0(signif(cor_mt, 2), "\n(", signif(p_mt, 1), ")"),
               setStdMargins = FALSE, main = "Module-condition correlation")
dev.off()

saveRDS(list(net = net, power = power, datExpr_genes = colnames(datExpr),
             module_trait = mt), file.path(DATA, "09_wgcna.rds"))
msg("wrote", file.path(DATA, "09_wgcna.rds"))
