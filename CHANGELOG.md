# Changelog

All changes that alter results get an entry and a version bump. Tag the repo
at each version (`git tag -a v0.9.0 -m "..."`; `git push --tags`). The version
in `VERSION` is written into every run's `provenance/` folder and the run
report, so a methods section can cite it.

Versioning: MAJOR.MINOR.PATCH. MINOR for new steps or changed defaults
(results change), PATCH for documentation and bug fixes that do not change
results. v1.0.0 is reserved for the first validated run (see Validated runs).

## [Unreleased]

- Landing pages tightened: track cards are a description and a button, the
  sister site is a one-line pointer, and the "which track" table moved to its
  own page (`which_track.qmd`, navbar "Which track" on both sites).

## [0.14.0] - 2026-12-11

Publishing, testing and release tooling (upgrades 1, 2 and 4 to 18 of the
0.13.2 review). Analysis results are unchanged; the run report now shows
only the tracks that ran.

- **Lighter pages.** `embed-resources` is off for the two sites (pages
  share one copy of the theme, scripts and fonts); only the root landing
  page stays a single file.
- **Published by GitHub Actions.** `.github/workflows/publish.yml` renders
  with `tools/render_all.sh` and deploys to Pages on every push to main;
  `docs/` is no longer committed (`.gitignore`). Pages source must be
  set to "GitHub Actions" once.
- **Bulk CI test.** `tools/make_test_bulk.py` simulates a six-sample salmon
  run with 30 planted genes; the new `bulk` job in `checks.yml` runs B04
  with deseq2, edger and limma and then B05, and `tests/bulk_smoke.R`
  checks the planted genes and their GO term are found.
- **Old URLs.** `tools/make_redirect_stub.py` writes `redirect_stub/`, a
  tiny site for the old `lab_scRNAseq_workflow` Pages address that forwards
  every old page to its new home. `tools/redirects.py` stops writing the
  in-site redirect pages from v1.0.0 (`KEEP_REDIRECTS=1` keeps them).
- **Run report.** `report.qmd` shows only the sections of the tracks that
  have results, lists them in the Run table, and no longer uses the
  undefined `WORK` in the bulk section.
- **Page dates from git.** `tools/git_mtimes.py` sets each source file's
  time to its last commit, so "Modified" dates on the sites are true after
  a fresh clone.
- **Dark mode** (`custom-dark.scss`, toggle in the navbar), **link preview
  cards** (`images/og_{sc,bulk,root}.png` from `tools/make_og_cards.sh`),
  and a **search hint** that offers the same search on the other site
  (`_xsearch.html`).
- **Validation figures.** `{{< valfig … >}}` on 13 step pages shows the
  figure from a validated run once `tools/collect_validation_figures.sh`
  has copied it into `images/validation/` (list: `config/validation_figures.tsv`);
  nothing shows until then.
- **v1.0 to-do list moved to GitHub issues.** `TODO_v1.0.md` is gone;
  `tools/make_v1_issues.py` creates its 18 items as issues under a "v1.0"
  milestone (`tools/v1_issues.json`).
- **Releases.** `tools/release.sh` tags a version if needed and publishes
  a GitHub Release with that version's CHANGELOG section.
- **Pre-commit hook** (`tools/install_hooks.sh`) runs the generated-file
  checks before each commit; **monthly outside-link check**
  (`.github/workflows/external_links.yml`, lychee) opens an issue on a dead link.

## [0.13.2] - 2026-12-10

An audit of the repository and both sites after the split and the rename.
Single-cell results are identical to 0.13.1; the bulk chains now also
render the run report, and `DE_BLOCK` with limma no longer stops on a
within-level contrast.

- **GitHub checks fixed.** `checks.yml` installs only the hard dependencies
  of the R packages it needs (the default also pulled the suggested BPCells,
  which is not on CRAN, so the dependency solve failed before preflight
  ran), and the site job looks for Quarto warnings in the render logs
  instead of any line containing "error" (a note from the link check about
  the handbook's missing `anchors.txt` failed it). `check_links.py` words
  that case as a note.
- **The unit tests run, and pass.** They had never run in CI. Fixed on the
  way: `run_de()` with `DE_METHOD=limma` and `DE_BLOCK` stopped with
  "missing value where TRUE/FALSE needed" when a within-level contrast left
  too few samples per block to estimate the correlation; it now fits that
  contrast without the block and says so in the log. The planted-gene test
  allows one of ten genes below a log2 fold change of 1 (count noise).
- **Run report.** `submit_bulk.sh` and `submit_bulk_atac.sh` submit
  `render_report.sbatch` as the last job (the report already had a bulk
  section). `submit_all.sh` with both `GRN_METHOD` and `LIANA=1` no longer
  drops the GRN job from the report's dependencies.
- **Bulk site.** 00 (stage check), the run report and Tools you run by hand
  are in the Bulk Steps menu and on the hub; their Connections boxes link to
  this site's crosswalk (`track = both` in `config/crosswalk.tsv`). The 00
  page names the first step of every track. The GEO page covers bulk RNA
  and ATAC deposits.
- **Text after the split.** The home page's menu paragraph, Reference and
  Learn hubs name this site's Steps menu only; scRNA-seq is steps 00 to 18
  everywhere (was 00 to 17 in four places); README layout, CONTRIBUTING,
  the pull-request template, `learn/contributing.qmd`,
  `scripts/templates/step_template.R` and `TODO_v1.0.md` describe the
  profile files, hubs and `render_all.sh` instead of the one-site layout.
  Comments and one stage-check message that named moved pages
  (`learn/talapas`, `learn/gc3f`, `learn/conda`, ...) name the handbook page.
- **Look.** Cards in a row have equal heights with their buttons aligned;
  banner images on the SC Steps, Bulk Steps, Learn and Reference hubs; a
  bulk hero image on the bulk home page; a navbar mark and favicon
  (`images/mark.svg`); headings in the site teal; a palette stripe above the
  footer; links that leave for the other analysis site carry ↗
  (`tools/crosslink.lua` adds class `xsite`). The images are drawn by
  `tools/make_banners.py`.

## [0.13.1] - 2026-12-10

The repository was renamed from `lab_scRNAseq_workflow` to
`lab_rnaseq_atacseq`, to say that it holds both RNA-seq and ATAC-seq
workflows (single-cell and bulk). The sites moved with it, to
https://wcresko.github.io/lab_rnaseq_atacseq/ (`sc/`, `bulk/`). GitHub
forwards the old repository URL for git and the web, but not the old Pages
address, so every link now uses the new one. No script or setting changed;
results are identical to 0.13.0.

- Site URLs and repository links updated in `_quarto.yml`,
  `_quarto-sc.yml`, `_quarto-bulk.yml`, `_quarto-root.yml`,
  `_variables.yml`, `index.qmd`, `index_root.qmd`, `README.md`, `LICENSE`,
  `references.bib`, `learn/methods.qmd`, `learn/contributing.qmd`,
  `tools/methods_text.R`, `tools/package_results.sh` and
  `tools/new_project.sh`. Several of these still pointed at
  `scrnaseq_pipeline`, a name the repository never had.
- The Talapas clone folder in `tools/storage_report.scrontab` and the
  container labels (`containers/r.def`, `containers/bulk.def`) now use the
  new name. A fresh `git clone` makes a `lab_rnaseq_atacseq/` folder.
- The methods text and the BibTeX entry name the workflow "Cresko Lab bulk
  and single cell analysis workflow" (the methods page's example entry was
  still at 0.11.0).

## [0.13.0] - 2026-12-10

The one site became three. The computing pages (Talapas, SLURM, conda and
containers, Positron and Jupyter, Git, onboarding and offboarding, lab
rules for computing, data management, GC3F, the general cheat sheets,
file formats and glossary terms) moved to the lab's new computing
handbook, github.com/wcresko/lab_computing. This repository now renders two
sites with Quarto profiles: the single-cell site (`docs/sc/`) and the bulk
site (`docs/bulk/`), with a one-page landing at the root and a redirect at
every old URL. No script or setting changed; results are identical to
0.12.0.

- `_quarto.yml` is the shared part; `_quarto-sc.yml`, `_quarto-bulk.yml`
  and `_quarto-root.yml` hold each site's title, navbar, page list and
  output folder. `bash tools/render_all.sh` renders everything (use it
  instead of `quarto render`).
- `tools/crosslink.lua` rewrites a link to a page the current site does
  not render into an absolute URL on the site that does, so shared pages
  (design, methods, Troubleshooting) keep their cross-track links.
  `_variables.yml` gained `core`, `sc` and `bulk`; links to the handbook
  are written `{{< var core >}}/…`.
- Per-site content with `when-profile` blocks: the home page, Setting up
  and running, the Config Reference, Troubleshooting (symptoms and rerun
  tables), the Learn and Reference hubs, cheat sheets, file formats, the
  glossary, Your first run.
- Generated sources: `config/glossary.tsv` (term, tags, definition;
  `tools/glossary_build.py` writes `learn/_glossary_{sc,bulk}.md`),
  `config/symptoms.tsv` (the error table, with a `tracks` column) and a
  `tracks` column in `config/config_doc_sections.tsv`
  (`tools/config_doc.py` writes `_config_tables_{sc,bulk}.md` and
  `_symptoms_{sc,bulk}.md`).
- New short pages that keep the pipeline-specific half of what moved:
  `learn/first_run.qmd` (replaces onboarding; the interactive-session
  objects table lives here), `learn/environments.qmd` (replaces conda; the
  env table, build, shared set and container settings),
  `learn/registry.qmd` (the delivery record and the run registry),
  `learn/nfcore.qmd` (split from other_toolchains; bulk site). Lab rules,
  help, cheat sheets, file formats and the glossary stay, shortened to the
  analysis part. The depth calculator moved from the GC3F page to
  `learn/design.qmd#depth`.
- Removed: `learn/{talapas,conda,interactive,git,onboarding,offboarding,data_management,gc3f}.qmd`
  (their content, generalised, is on the handbook).
- `tools/redirects.py` + `_redirects.tsv`: 110 redirect pages for the old
  one-site URLs (meta refresh plus a script that carries the `#anchor`).
- `tools/check_links.py` checks links to the other two sites too, locally
  or against the `anchors.txt` each site publishes (`tools/anchors.py`);
  `tools/site_check.py` is preflight step 13 (profiles, filter, redirects
  and moved pages agree).
- `.github/workflows/checks.yml` renders all three sites.

## [0.12.0] - 2026-12-10

Deep audit 5: statistics the lab's bulk papers used, ENCODE QC for bulk
ATAC, multiplexed and GPU-corrected single-cell inputs, regulatory
networks, a shared-environment story for Talapas, tests and continuous
checks, and the site split into SC and Bulk steps. Every new behaviour is
off by default; a run with an unchanged `config.sh` gives the same
numbers as 0.11 except that every step is now seeded by `SEED`.

### Added
- **DE engine** (`wf_common.R`, shared by 07, A07, B04, BA04): `DE_ALPHA`
  (every summary now has `alpha` and `n_sig` columns), `DE_FILTER`
  cpm/filterbyexpr/total with `gene_filter.tsv`, `DE_BLOCK` (random
  effect in limma, fixed otherwise, nested blocks refused),
  `DE_INTERACTIONS` with `DE_INTERACTION_RESIDUALS` outer-tail screen
  (`DE_INTERACTION_TAIL`), `DE_PERMANOVA` (vegan nMDS, adonis2 by term,
  betadisper), `DE_SVA` with `DE_SVA_MAX_R2` guard, `SEX_CHROM` sex check
  and `sex_biased_*.tsv`, within-level contrasts `alt_vs_ref@col=level`,
  `check_batches()` warnings, batch-coloured PCAs in B04.
- **One seed**: `SEED` in `config.sh` reaches every R and Python step.
- **Bulk ATAC QC to ENCODE standards**: NRF, PBC1, PBC2 (BA02), FRiP
  (BA03), `BATAC_MIN_*`/`BATAC_MAX_*` thresholds and a `flags` column in
  `qc_all_samples.tsv` (BA04), `BATAC_IDR=1` replicate IDR,
  `BATAC_MIN_REPLICATES` in `submit_bulk_atac.sh`.
- **Bulk RNA strandedness**: `strandedness.tsv` from salmon's
  `lib_format_counts.json` or RSeQC `infer_experiment` (STAR,
  `BULK_GENES_BED12`), B04 stops on disagreement (`BULK_STRAND_CHECK`,
  `BULK_MIN_COMPATIBLE`).
- **scATAC**: `ATAC_DEPTHCOR_MAX` drops depth-correlated LSI components
  (`lsi_depth_correlation.tsv`).
- **Stage check as a job**: the checksum part of `00_stage_check.sh` is
  `00_stage_check.sbatch` on `PART_TOOLS`; the submit scripts wait on it
  (`stage_dep`, `dep_join` in `wf_slurm.sh`); batch-confounding, multiplex
  column and environment path checks.
- **New steps**: `02m_cellranger_multi.sbatch` (`MULTIPLEX` cellplex/ocm/hto,
  `HTO_FEATURE_REF`, `config/multi_template.csv`), `03a_cellbender.sbatch`
  (`AMBIENT=cellbender`, `envs/environment_cellbender.yml`),
  `18_grn.sbatch` with `18_grn.py` (pySCENIC) and `18_grn.R` (Pando)
  (`GRN_*`, `envs/environment_grn.yml`).
- **Method options**: `HVG_METHOD` vst/deviance/pearson and `SKETCH_N`
  (05); `ANNOTATION_METHOD` markers/transfer/celltypist with
  `reference_mapping_*.tsv` (06); `TRAJECTORY_METHOD=cellrank` with
  CellRank 2 outputs (12); `KEGG_METHOD=gage`, `PATHVIEW`,
  `GO_SOURCE=ensembl` via biomaRt with a shared cache (14);
  `config/markers_zebrafish_core.tsv`; `tools/power_pseudobulk.R
  --from-atlas`; `tools/compare_published.R`.
- **Talapas**: `envs/build_envs.sh` (`--prefix`, `--shared`, `--lock`,
  `--with-optional`), `ENV_PREFIX_DIR` resolved at the end of `config.sh`,
  `tools/run_tool.sh` on `PART_TOOLS`, `CONTAINER_DIR`,
  `tools/storage_report.scrontab`, `tools/package_results.sh --archive`
  into `ARCHIVE_DIR` with sha256, `config/software_inventory.tsv` and
  `tools/check_software.sh --latest`, `software_versions.tsv` in every
  run's provenance.
- **Process**: `.shellcheckrc` and shellcheck-clean scripts; testthat
  tests (`tests/run_tests.R`, design and engine); preflight steps 10 to
  12 (shellcheck, tests, version agreement and lock freshness);
  `.github/workflows/checks.yml` (preflight with R, render, link check)
  and `version_watch.yml` (monthly); issue forms; `tools/check_links.py`;
  CC BY 4.0 for the documentation text; release checklist
  (`learn/contributing.qmd#release`).
- **Site**: pages for 02m, 03a, 18 and `learn/offboarding.qmd`; site-url,
  repo-url, edit/issue links and last-modified dates; a track chooser on
  the home page; Reference gains the software inventory table
  (`_software_inventory.md` from `tools/config_doc.py`); ENCODE
  thresholds on Bulk concepts; RACS and GC3F contacts on Getting help;
  the bulk practice route and Small et al. 2017 expected numbers;
  stratified batch scheme and power pointer on Design; shared-environment
  and build sections on Conda; `run_tool.sh` table on Talapas; archive
  section on Data management; FigR and GLUE on Beyond; `#universe` on 14;
  blocks/interactions/perMANOVA/SVA explained on 07; new glossary, file
  format, reading, sample-sheet (`prep_batch`, `seq_batch`, gnotobiotic
  and multiplex columns) and Troubleshooting entries; the Small et al.
  2017 reproduce row and `small2017gut`, `weiler2024cellrank2`,
  `aibar2017scenic`, `fleck2023pando` in `references.bib`.
- `tools/methods_text.R` describes every new option.

### Changed
- Summary tables: `n_sig_padj05` is now `n_sig` with an `alpha` column
  (readers accept both).
- `scripts/run_bulk_steps.sbatch` runs B05 when `GO_SOURCE=ensembl` even
  without eggNOG annotations.
- `report.qmd` gains a scATAC section and reads J01's
  `atac_cluster_vs_rna_label.tsv`.
- `library(Seurat)` in `wf_common.R` is skipped when `WF_NO_SEURAT=1`
  (tests).
### Changed
- **SC Steps and Bulk Steps.** The Steps menu is split in two: `sc_steps.qmd`
  (scRNA-seq, scATAC-seq, joining, species notes, tools) and
  `bulk_steps.qmd` (bulk RNA-seq, bulk ATAC-seq, bulk design notes), each
  with its half of the crosswalk (`_crosswalk_sc.md`, `_crosswalk_bulk.md`;
  `config/crosswalk.tsv` gains a `track` column). `Steps.qmd` keeps what every
  track shares: one-time setup, how to run, the two-pass loop, outputs,
  resources and checkpoints. Navbar: Home · SC Steps · Bulk Steps · Learn ·
  Reference.
- **Positron and Jupyter** replaces "Working interactively": Positron Remote
  SSH to a compute node held with `salloc` (`talapas-node` host), the lab
  environments as interpreters, Jupyter Lab on Open OnDemand with the lab
  environments registered as kernels (`r-irkernel` added to the R env).
  RStudio mentions updated across Talapas, Troubleshooting, practice and
  glossary pages.
- Every `bash` block on the site has one blank line between commands
  (`tools/format_code_blocks.py`; preflight step 9).

### Added
- `learn/onboarding.qmd#positron`: connect Positron to Talapas step by step
  (key, `~/.ssh/config`, first connection, opening a folder, compute node).
- `tools/positron_setup.sh`: prints or appends the `talapas` and
  `talapas-node` SSH host entries.
- `tools/format_code_blocks.py`.

## [0.11.0] - 2026-12-09

Deep audit #4: code fixes, bulk validation and container, and a simpler site.

### Fixed (results could change; MINOR)
- `tools/cross_species_integrate.R`: stray top-level `else` made the script
  unparseable.
- BA06 and `run_bulk_atac_steps.sbatch` read `${ATAC_DATA}/A06_annotated.rds`
  (the scATAC object that exists) instead of a nonexistent `A05_clustered.rds`.
- `tools/power_pseudobulk.R`: pilot dispersions estimated on a DESeq'd object.
- `tools/sweep.sh` creates `<sweep>/workflow/logs` so SLURM can write logs.
- `envs/environment_atac.yml` adds edgeR and limma (needed by `run_de()`);
  `envs/environment_r.yml` adds r-tidyr.
- `00_stage_check.sh` verifies `STARSOLO_WHITELIST` when `COUNTER=starsolo`.
- `tools/methods_text.R` reads the folders and columns the steps write
  (05_cluster, 07_de, `doublet_summary.tsv`, `n_sig_padj05`) and lists
  packages used with `::`.
- `tools/package_results.sh` no longer nests `provenance/provenance` and
  includes `decisions.md`.
- 09c connectivity drop-out capped at `WGCNA_DROPOUT_MAX_GENES` (500).
- `run_R_steps.sbatch` writes `package_versions.tsv` into provenance.

### Added
- **Bulk validation**: `validate/fetch_test_data.sh bulk | bulk_atac | all`
  downloads the nf-core *S. cerevisiae* test sets; `validate/validate_run.sh
  bulk | bulk_atac` with `validate/config_test_bulk.sh`,
  `samples_test_bulk*.tsv` and ranges.
- **Bulk container** `containers/bulk.def` and `BULK_CONTAINER`;
  `scripts/wf_env.sh::use_env` lets every bulk and STARsolo job run inside a
  container or a conda environment with one line.
- `tools/config_doc.py`: the Config Reference tables are generated from
  `config/config.sh` plus `config/config_doc_notes.tsv` and
  `config_doc_sections.tsv` into `_config_tables.md`; preflight step 7 fails
  when they are stale or a variable is undocumented. 31 previously missing
  variables documented.
- `tools/worked_example_fill.sh`: prints the numbers and copies the figures
  the worked example needs from a finished run.
- Preflight: `# preflight: builtin VAR` declarations in scripts, tools and
  validate replace the hand-kept list.
- Learn pages: bulk concepts, reading the figures, working interactively
  (OnDemand RStudio, Jupyter, srun), lab rules, learning paths by role
  (onboarding), "before you design the experiment" (which analysis), expected
  numbers for the practice run; an "Expected:" line on every step page.
- Reference: Config "Settings that matter"; Troubleshooting "Find your error"
  table of messages; bulk gotchas; glossary (+18 bulk terms), file formats,
  cheat sheets for the bulk tools.
- Steps: the four-track diagram, one-time setup, species and design notes,
  resources per job (wall time to be filled from the validated runs).
- **Steps ↔ Learn ↔ Reference crosswalk**: `config/crosswalk.tsv` has one row
  per step page (its Learn section, figures page, Config section and
  Troubleshooting section); `tools/crosswalk.py` writes the table into the
  three hub pages (`Steps.qmd#crosswalk`, `learn/index.qmd`, `Reference.qmd`),
  a "Connections" box on every step page and a "Connections" section on
  every Learn page a step maps to; Config sections list the steps that read
  them. Preflight step 8 fails when a step page has no row.
- Landing page: an original cell-cluster banner (`images/hero_cells.svg`)
  instead of the flowchart.

### Changed (site and docs; no results change)
- Site title "Cresko Lab bulk and single cell analysis" (also the
  `cresko2026pipeline` entry and the report title). Menus: Home · Steps ·
  Learn · Reference, each with a hub page.
- `Steps.qmd` absorbed the Run Guide; `RUN_GUIDE.qmd` removed (URL redirects).
- One page per track for launching: `guides/submit_all.qmd`,
  `submit_atac.qmd`, `submit_bulk.qmd`, `submit_bulk_atac.qmd` absorbed the
  `run_*_steps` job pages (URLs redirect).
- Learn: containers folded into `conda.qmd`, the registry into
  `data_management.qmd`, the decision log into `review.qmd`, nf-core and the
  scATAC alternatives into `other_toolchains.qmd` (all URLs redirect).
- Troubleshooting: one checkpoint-and-rerun table per track replaces the
  recipes repeated across pages. Tools page grouped before / after / housekeeping.
- "New in 0.9 / 0.10" headings retired on the step pages. README and
  TODO_v1.0.md rewritten for the four tracks.

## [0.10.0] - 2026-12-09

### Added
- **Bulk RNA-seq track** B01–B07 (`submit_bulk.sh`, `run_bulk_steps.sbatch`,
  `envs/environment_bulk.yml`, `config/samples_bulk.tsv`): salmon decoy
  index / STAR, fastp + MultiQC, tximport, the shared DE engine, enrichment
  (`14_enrichment.R --bulk`), bulk-versus-summed-single-cell check (B06) and
  MuSiC / BayesPrism deconvolution (B07).
- **Bulk ATAC-seq track** BA01–BA06 (`submit_bulk_atac.sh`,
  `run_bulk_atac_steps.sbatch`, `config/samples_bulk_atac.tsv`): bowtie2,
  MAPQ / mito / duplicate filtering with TSS-enrichment QC, MACS3 consensus
  (default) or Genrich (`ATAC_BULK_PEAKS`), featureCounts, differential
  accessibility with nearest-gene annotation, motif enrichment in changed
  peaks, overlap with the scATAC peaks.
- `wf_common.R::run_de()`: one DE engine for 07, B04 and BA04 with
  `DE_METHOD = deseq2 | edger | limma`; `read_samples(path)`.
- `wf_ref.sh`: shared reference preparation (`MITO_FASTA` / `MITO_GTF`
  appended, biotype filter) used by 01, 01b, A01, B01, BA01; pipefish preset
  appends NC_065499.1.
- `wf_slurm.sh` + `SLURM_PARTITION` / `PART_*`: per-step partition choice in
  every submit script.
- STARsolo alternative (`COUNTER=starsolo`; 01b, 02b) writing the Cell Ranger
  layout; `KEEP_BAM=0` deletes BAMs after velocyto; `COUNTS_ON_SCRATCH`.
- `tools/contamination_screen.sbatch` (`CONTAM_SCREEN=1`): FastQ Screen /
  Kraken2 / genome mapping rate per sample.
- Step 14: KEGG pathways through orthologs (`KEGG=1`, `KEGG_VIA`), own
  `.gmt` sets (`GENE_SETS_GMT`), cluster-marker enrichment (`ENRICH_MARKERS`).
- `00_stage_check.sh bulk | bulk_atac`; the lab delivery record
  (`config/delivery_record_template.txt`: lab manager's duplicate copy and
  barcode map required before a run) and the `/scratch` group check.
- `LAB_SHARED` (`/projects/${PIRG}/shared`) layout for refs, orthologs,
  markers, motifs, contamination databases and environments
  (`config/shared_layout.md`); presets point there when it exists.

- **The papers' methods as options** (Healey et al. 2025 eLife; Healey et al.
  2026 bioRxiv): `DOUBLET_METHOD=scrublet|both`, `QC_MAX_COUNTS`,
  dissociation-stress and sex-check scores (`STRESS_GENES_TSV`,
  `SEX_GENES_TSV`), `NORM_METHOD=sct|scran`, `INTEGRATION_METHOD=cca|rpca|none`
  with `INTEGRATION_GROUP` and before/after UMAPs, `PC_SWEEP`, per-cluster
  LISI, specific-marker tables with the 60/10 rule, UCell scoring,
  annotation suggestions, `CONSERVED_MARKERS_BY`, `CYTOTRACE=1`.
- **Cross-species**: GENESPACE mode of `make_ortholog_table.R`,
  `tools/rename_matrix.R`, `tools/cross_species_integrate.R` for N objects
  (SCT + CCA, equal downsampling, PC sweep), `tools/compare_nhoods.R`
  (miloR neighbourhood correlation), step **17** cross-species DE
  (`CROSS_SPECIES_DE=1`).
- **Single-cell WGCNA** (`WGCNA_MODE=cells`): bicor network, dynamic tree
  cut, module–cluster permutation statistics, kME, hub genes, Cytoscape
  export; **09c** hub drop-out (`WGCNA_CONNECTIVITY=1`).
- `tools/sweep.sh` (parameter sweeps in disposable sub-runs),
  `tools/methods_text.R` (methods draft from provenance),
  `tools/package_results.sh` (Dryad bundle), `config/decisions_template.md`
  (decision log, created by `new_project.sh`), `tools/power_pseudobulk.R`,
  `tools/make_stress_genes.R`, `tools/make_atlas_markers.R`,
  `tools/registry_add.sh` + `runs/registry.tsv`, `tools/storage_report.sh`,
  `tools/make_shared_area.sh`.
- Learn pages: GC3F, Talapas storage and partitions, data lifecycle,
  species pages (pipefish, stickleback, daphnia), nf-core, run registry,
  reviewing an analysis, the decision log, Iso-Seq annotation, conserved
  elements, beyond the pipeline, reproducing a published analysis;
  `references.bib` +31 entries.

### Changed
- Step 07 uses `run_de()`; its outputs are unchanged for `DE_METHOD=deseq2`.
- QC adds `QC_MAX_COUNTS`; presets carry the papers' QC thresholds.

### Changed (site and docs only; PATCH)
- Site restructured around one **Steps** page: every step in order with a
  plain-language line, its step page, the workshop chapter and the script
  download; data-flow diagrams and the checkpoint table moved there.
  `Reference.qmd` and `guides/index.qmd` removed (their URLs redirect).
  Menus: Home · Run · Steps · Learn.
- Every step page has the same shape; the former Step Reference entries are
  the "Exactly what it reads, writes and checks" section of each page.
  09b and 10b are sections of 09 and 10.
- All note and warning boxes rewritten as titled bullet lists.
- Plain-language "Why it matters" context added to the thinner step pages,
  and an "In plain words" paragraph at the top of every script (shown by
  `--help`).
- Citations through `references.bib` only; `CITATION.cff` removed
  (`learn/methods.qmd#cite`). Default PIRG is `nereus`.

### Added
- `learn/atac_concepts.qmd` (scATAC-seq: how it works) from the workshop's
  chromatin chapters, lectures and tutorials; A-track pages enriched (output
  files, QC metrics table, TF-IDF/LSI rationale, HOMER alternative, Multiome
  via cellranger-arc); glossary (+16 chromatin terms), reading list, practice
  route and file-formats page extended for ATAC.

## [0.9.0] - 2026-12-08

### Added
- Per-script guides (RNA 00–16, ATAC A01–A09, J01, J02, tools), Learn pages, glossary,
  GEO page; Run / Guides / Learn navigation.
- scATAC-seq track (A01–A09, J01, J02), `submit_atac.sh`, `run_ATAC_steps.sbatch`,
  `envs/environment_atac.yml`.
- QC: `QC_MODE=mad` adaptive per-sample thresholds; knee plots and optional
  `emptyDrops` cell calling; ribosomal % and complexity; mito-gene warning.
- Ambient RNA: manual SoupX contamination fallback (`SOUPX_CONTAMINATION`).
- Cell-cycle scoring through orthologs (`CC_GENES_TSV`, `CC_REGRESS`).
- Clustering resolution sweep (clustree + silhouette) in step 05.
- Integration mixing metric (kNN sample entropy, LISI when available).
- `NORM_METHOD=sct` (SCTransform v2) option.
- Sub-clustering tool and `annotation_log` template.
- propeller cell-type composition test (step 08).
- Pseudobulk QC: `PB_MIN_CELLS`, per-cell-type sample PCA, `lfcShrink`.
- Flexible designs: `DE_DESIGN`, `DE_FACTOR`, `DE_REFERENCE`, `DE_CONTRASTS`
  (steps 07, 08, A07).
- Optional steps: 09b hdWGCNA, 10b tradeSeq, 15 LIANA cell–cell communication,
  16 SAMap cross-species, A09 peak–gene links and footprinting, J02 Multiome WNN.
- fgsea ranked enrichment in step 14; scVelo `VELOCITY_MODE`.
- ATAC: per-cluster MACS3 peak calling (`ATAC_PEAKS=macs3`), AMULET doublets,
  CIS-BP motif option.
- Tools: ortholog table, cell-cycle gene mapping, mito gene finder, gene-end
  extension (GeneExt), ShinyCell export, `new_project.sh`.
- Validation scaffold (`validate/`), Apptainer definitions
  (`containers/`), `VERSION`, this changelog.
- `LICENSE` (MIT), a `cresko2026pipeline` BibTeX entry and "How to cite"
  section, pull-request and issue templates,
  `TODO_v1.0.md`.
- `SLURM_MAIL` failure e-mails and `--account=${PIRG}` passed by the submit
  scripts (`SB_OPTS`); `SPECIES_PRESET` with `config/presets/` for Daphnia,
  stickleback and pipefish; `00_stage_check.sh` now checks config paths,
  the DE design against the sample sheet, and the conda envs.
- Guides: 09b and 10b folded into the 09 and 10 guides as option sections
  (old URLs redirect); runner guides numbered by the steps they run.
- `scripts/preflight.sh` static checks; `--help` on every R and Python step;
  `tools/compare_runs.R`.
- Glossary entries for the 0.9 methods; reading list extended (tradeSeq,
  LIANA, SAMap, ATAC, species preparation).
- Cell Ranger flags made explicit: `CR_CHEMISTRY`, `CR_INCLUDE_INTRONS`,
  `SAMPLE_TYPE`.

### Fixed
- Rerun recipes, checkpoint names, step numbering in RUN_GUIDE and scripts;
  `00_stage_check.sh` prefix check; skip-if-done in 02 and 11.

## [0.1.0] - 2026-12-05
- First site: README, Run Guide, Steps page, scripts 00–14.
