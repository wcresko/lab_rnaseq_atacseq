# Mitochondrial gene lists

`MITO_GENES_FILE` in config.sh points at a text file with one gene id per line
(ids exactly as in the Cell Ranger matrix). Use it when the GTF has no common
mito prefix (`MITO_PATTERN`). `standard_names.txt` is the 13 animal mt protein
genes under their usual aliases, used by `tools/find_mito_genes.sh`.

Make a list: `bash tools/find_mito_genes.sh ref/species.genes.gtf <mito_contig>`
then copy the printed ids to `config/mito_genes/<species>.txt` and set
`MITO_GENES_FILE=${WF}/config/mito_genes/<species>.txt`.

If a species has NO mito genes in its annotation (common for draft
assemblies that dropped the mt contig), 03 warns and the mito filter is
skipped; QC_MODE=mad on genes/UMIs still catches most damaged cells.
