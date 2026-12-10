# The lab's shared area on Talapas: `/projects/nereus/shared/`

One copy of everything that is built once and used by every run, so nobody
rebuilds a Cell Ranger reference or re-downloads the eggNOG database.
`LAB_SHARED` in `config.sh` points here; the species presets use it
automatically when the species folder exists. `tools/make_shared_area.sh`
creates the layout and this README.

```
/projects/nereus/shared/
  README.md                       this file, plus who built what and when (append a line per item)
  refs/<species>/                 <species>.genome.fa, <species>.genes.gtf, <species>.proteins.fa,
                                  cellranger_<species>/, cellranger_atac_<species>/,
                                  star_<species>/, salmon_<species>/, bowtie2_<species>/,
                                  mito_genes.txt, NC_*.fa (appended mito genomes), SOURCES.md
  eggnog_data/                    emapper databases (~50 GB; EGGNOG_DATA)
  orthologs/                      <species>_orthologs.tsv (tools/make_ortholog_table.R),
                                  cc_genes_<species>.tsv, GENESPACE runs
  markers/<species>/              atlas marker sets (tools/make_atlas_markers.R),
                                  stress_genes.txt, sex_genes.tsv
  motifs/                         CIS-BP downloads and cisbp_<species>.rds (ATAC_CISBP_DIR)
  contamination/                  fastq_screen.conf + its indexes, Kraken2 db (CONTAM_DB)
  containers/                     .sif images (R_CONTAINER, ATAC_CONTAINER, PY_CONTAINER)
  envs/                           conda lock files of the environments in use
  validation/                     validate/fetch_test_data.sh output (one copy)
  registry/                       runs/registry.tsv mirror (tools/registry_add.sh)
```

Rules: everything here is group-readable; only the person who built a
resource edits it; every folder has a `SOURCES.md` with download URLs,
versions and dates; nothing under `refs/` is ever modified in place (a new
assembly is a new folder). Nothing on Talapas is backed up: the sources
listed in `SOURCES.md` are the backup.
