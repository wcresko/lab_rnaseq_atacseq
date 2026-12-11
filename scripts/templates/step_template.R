# NN_short_name.R - ONE-LINE PURPOSE (workshop Module X)
# In:  ${DATA}/<previous>.rds      Out: ${DATA}/NN_<name>.rds, ${OUT}/NN_<name>/
# Config: MY_SETTING (default ...), see Config.qmd#cfg-...
#
# Checklist for a new step (CONTRIBUTING.md):
#   [ ] add to run_R_steps.sbatch: checkpoint map + steps list
#   [ ] guides/NN_*.qmd from guides/_template.qmd, a row in the hub (sc_steps.qmd
#       or bulk_steps.qmd) and the checkpoint table of Troubleshooting.qmd, the
#       menu in _quarto-sc.yml or _quarto-bulk.yml, a row in config/crosswalk.tsv,
#       new variables in config.sh + config/config_doc_notes.tsv
#   [ ] VERSION bump + CHANGELOG entry

source("wf_common.R")
suppressPackageStartupMessages({ library(Seurat) })   # add what you need
od  <- outdir("NN_name")                               # ${OUT}/NN_name/
obj <- readRDS(file.path(DATA, "06_annotated.rds"))   # the input checkpoint
my_setting <- evn("MY_SETTING", 10)                   # numeric config value
my_flag    <- ev("MY_FLAG", "")                       # string config value

msg("starting NN with", ncol(obj), "cells; MY_SETTING =", my_setting)

# ---- the work -------------------------------------------------------------------
# result <- ...

# ---- outputs: tables through write_tsv(), figures through save_plot() ----------
# write_tsv(result_table, file.path(od, "result.tsv"))
# safe_plot(save_plot(my_ggplot, file.path(od, "result.pdf"), w = 8, h = 6))

# ---- checkpoint: the file run_R_steps.sbatch checks -------------------------------
saveRDS(obj, file.path(DATA, "NN_name.rds"))
msg("wrote", file.path(DATA, "NN_name.rds"))
