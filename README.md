# Cresko Lab bulk and single cell analysis

The Cresko Laboratory's (University of Oregon) pipeline for our own
sequencing data on the Talapas2 HPC cluster, from the FASTQs GC3F delivers
to the tables and figures a paper is built on. Four tracks share one
configuration file, one reference, one experimental design and one
enrichment step:

| Track | Steps | Launch |
|---|---|---|
| 10x scRNA-seq | 00 stage check, 01 reference, 02 Cell Ranger (or STARsolo; 02m cellranger multi for tagged samples), 03a CellBender (optional), 03 QC, 04 doublets, 05 integration and clustering, 06 markers and annotation, 07 pseudobulk DE, 08 differential abundance, 09 WGCNA, 10 trajectories, 11 velocyto, 12 scVelo (CellRank optional), 13 eggNOG, 14 enrichment; optional 15 LIANA, 16 SAMap, 17 cross-species DE, 18 gene regulatory networks | `scripts/submit_all.sh` |
| 10x scATAC-seq | A01 reference, A02 cellranger-atac, A03 QC and merge, A04 doublets, A05 LSI and clustering, A06 gene activity and labels, A07 differential accessibility, A08 motifs, A09 links and footprints; J01 label transfer, J02 Multiome | `scripts/submit_atac.sh` |
| Bulk RNA-seq | B01 salmon/STAR index, B02 fastp, B03 quantification, B04 DE, B05 enrichment, B06 bulk vs summed single cells, B07 deconvolution | `scripts/submit_bulk.sh` |
| Bulk ATAC-seq | BA01 bowtie2 index, BA02 align and filter, BA03 peaks and counts, BA04 differential accessibility, BA05 motifs, BA06 overlap with scATAC | `scripts/submit_bulk_atac.sh` |

Built for **non-model species** (*Daphnia lumholtzi*, *Gasterosteus
aculeatus*, *Syngnathus scovelli*): references from FASTA and GTF,
mitochondrial QC by pattern or list, marker-based annotation through
orthologs, eggNOG GO enrichment. Every step is checkpointed, every run ends
with a provenance folder and a citable version.

**Documentation:** two sites rendered from this repository (`docs/`, served
by GitHub Pages): the [single-cell site](https://wcresko.github.io/lab_rnaseq_atacseq/sc/)
(scRNA-seq, scATAC-seq) and the [bulk site](https://wcresko.github.io/lab_rnaseq_atacseq/bulk/)
(bulk RNA-seq, bulk ATAC-seq), with a landing page at the root. The
computing they rest on (Talapas, SLURM, environments, Positron, Git, data
management) is the lab's [computing handbook](https://wcresko.github.io/lab_computing/)
(github.com/wcresko/lab_computing). On either site start at the home page,
then the **SC Steps** or **Bulk Steps** menu (every step; setup, the
commands of every track, outputs and resources on the shared Setting up and
running page), the **Config Reference** and **Troubleshooting**.

## Using the pipeline

Clone the repository onto Talapas (or `bash tools/new_project.sh <name>`
for a versioned run folder), edit `config/config.sh` and the sample sheet,
build the conda environments (`bash envs/build_envs.sh all`, or point
`ENV_PREFIX_DIR` at the lab's shared set), then from `scripts/`:

```bash
./00_stage_check.sh [atac|bulk|bulk_atac]   # verify the delivery and the config
./submit_all.sh                             # or submit_atac.sh / submit_bulk.sh / submit_bulk_atac.sh
SKIP_REF=1 ./submit_all.sh                  # reruns, once the reference exists
```

Open `analysis/run_report.html` when it finishes. Full instructions: the
site's Steps page (`Steps.qmd`). Version: `VERSION` and `CHANGELOG.md`;
contributing: `CONTRIBUTING.md`. Cite the pipeline with the
`cresko2026pipeline` entry in `references.bib` (site: Methods → How to
cite), giving the version from your run's `provenance/pipeline_version.txt`.

## Building the websites

Two Quarto websites from one source tree, through Quarto profiles
(`_quarto.yml` is shared; `_quarto-sc.yml`, `_quarto-bulk.yml` and
`_quarto-root.yml` hold each site's title, navbar, page list and output
folder). **GitHub builds and publishes them**: on every push to `main`,
`.github/workflows/publish.yml` runs `tools/render_all.sh` and deploys
`docs/` to GitHub Pages. `docs/` is not committed; render locally only to
preview.

```bash
bash scripts/preflight.sh     # static checks: syntax, shellcheck, unit tests, generated tables, versions, site layout

bash tools/render_all.sh      # preview: regenerates the includes, renders root + sc + bulk into docs/, redirects, link check

python3 -m http.server -d docs 8000   # then open http://localhost:8000/
```

`render_all.sh` runs `tools/config_doc.py` (Config and symptom tables per
site), `tools/crosswalk.py` (Connections boxes), `tools/glossary_build.py`
(per-site glossaries from `config/glossary.tsv`),
`tools/format_code_blocks.py` and `tools/git_mtimes.py` (page dates from
git) first; `bash tools/render_all.sh sc` renders one site. A link to a page
the other site owns is rewritten by `tools/crosslink.lua` (and marked ↗);
links to the handbook are `{{< var core >}}/…`. `bash tools/install_hooks.sh`
adds a pre-commit hook that catches stale generated files before a commit.

GitHub also runs the checks on every pull request (`checks.yml`: preflight
with R and the unit tests; bulk DE and enrichment, B04 and B05, on a
simulated salmon run; then a render and a link check), a monthly
pinned-version check (`version_watch.yml`) and a monthly check of every
outside link (`external_links.yml`); the last two open an issue when
something needs attention. Releases follow the checklist on the site's
Contributing page (`tools/release.sh` tags and publishes the GitHub
Release). Code is MIT-licensed; the documentation text is CC BY 4.0
(`LICENSE`).

GitHub Pages setup (once): repo **Settings → Pages → Build and deployment →
Source: GitHub Actions**.

## Layout

```
_quarto.yml       shared site config (theme, footer, resources, bibliography, crosslink filter)
_quarto-sc.yml, _quarto-bulk.yml, _quarto-root.yml
                  per-site profiles: title, navbar, render list, output folder
index_root.qmd    the root landing page (docs/index.html) pointing at the three sites
_redirects.tsv    every URL of the old one-site layout -> its page now (tools/redirects.py)
index.qmd         each site's home page: banner, its two tracks and where to start
Steps.qmd         Setting up and running: one-time setup, how to run, two-pass loop,
                  what comes out, resources per job, checkpoints (shared by all tracks)
sc_steps.qmd      SC Steps hub: every scRNA-seq, scATAC-seq and join step, species notes, tools
bulk_steps.qmd    Bulk Steps hub: every bulk RNA-seq and bulk ATAC-seq step, bulk design notes
Config.qmd        every config.sh variable (tables generated by tools/config_doc.py
                  from config.sh + config/config_doc_notes.tsv -> _config_tables.md)
Troubleshooting.qmd  error-message table, checkpoint and rerun table, SLURM debugging, gotchas, FAQ
Reference.qmd     the Reference hub; learn/index.qmd is the Learn hub; the hubs share the
                  Steps/Learn/Reference crosswalk (_crosswalk*.md, from config/crosswalk.tsv via
                  tools/crosswalk.py, which also writes the "Connections" boxes on step and Learn pages)
guides/           one page per step (RNA 00-18, ATAC A01-A09, J01, J02, bulk B01-B07,
                  BA01-BA06), four launch pages (submit_*), tools, render_report;
                  _template.qmd for new step pages
learn/            background: first run, practice, the pipeline's environments, delivery
                  record and registry, lab rules; design, which analysis, sample sheet;
                  concepts, ATAC concepts, bulk concepts, reading figures, worked example,
                  species pages; methods, review and decision log, GEO; beyond the
                  pipeline, Iso-Seq annotation, conserved elements, other toolchains,
                  nf-core; validated runs, contributing, changelog, help, cheat sheets,
                  glossary, file formats, reading list. Talapas, SLURM, conda, Git,
                  Positron, GC3F and data management live on the computing handbook.
VERSION           pipeline version (also _variables.yml); CHANGELOG.md; CONTRIBUTING.md;
                  LICENSE (MIT). What remains before 1.0: the GitHub issues in the v1.0
                  milestone (tools/make_v1_issues.py created them)
.github/          pull-request and issue templates; workflows: publish.yml (render + deploy the
                  sites), checks.yml (preflight + render on every push and PR),
                  version_watch.yml and external_links.yml (monthly)
redirect_stub/    the stub site for the former repository name (tools/make_redirect_stub.py)
images/          banners, the bulk hero, the navbar mark (tools/make_banners.py),
                  hero_cells.svg, social preview cards og_*.png (tools/make_og_cards.sh);
                  diagrams/ holds the workshop SVGs used in Learn and guides; validation/
                  the validation runs' figures (tools/collect_validation_figures.sh)
references.bib    bibliography (workshop, pipeline, the lab's papers); cite with [@key]
_variables.yml    site variables: the three site URLs (core, sc, bulk), workshop URL, version
report.qmd        per-run report template (NOT rendered into the site;
                  rendered on Talapas by scripts/render_report.sbatch)
custom.scss, styles.css   theme and house callout styles
config/           config.sh + samples.tsv (edit per run); samples_atac/bulk/bulk_atac/
                  multiome.tsv; presets/ (one file per lab species, SPECIES_PRESET);
                  annotation_log_template.tsv; delivery_record_template.txt;
                  decisions_template.md; mito_genes/; geo_metadata_template.tsv;
                  config_doc_notes.tsv + config_doc_sections.tsv (Config Reference text)
envs/             conda recipes (R, Python, eggNOG, ATAC, SAMap, bulk, CellBender, GRN),
                  build_envs.sh, make_lockfiles.sh
scripts/          the numbered steps of all four tracks, the launchers (submit_*.sh),
                  the R jobs (run_*_steps.sbatch), wf_common.R / wf_atac.R / wf_ref.sh /
                  wf_slurm.sh / wf_env.sh helpers, preflight.sh, templates/step_template.R
tools/            helpers run by hand (ortholog table, gene lists, sweeps, cross-species,
                  methods text, packaging, registry, config_doc.py, ...)
runs/             the project's copy of the run registry
tests/            testthat unit tests of the design helpers and the DE engine (tests/run_tests.R);
                  bulk_smoke.R checks B04/B05 on the run tools/make_test_bulk.py simulates
validate/         test-data download (10x PBMC, nf-core yeast bulk sets), test configs,
                  acceptance check, expected/ ranges
containers/       Apptainer definitions (r, atac, python, bulk) + build script
logs/             SLURM job logs (contents git-ignored)
```

Lineage: the analytical backbone follows the lab's
[scRNA-seq workshop](https://github.com/wcresko/scRNAseq_tutorial); the
Steps page maps every script to its workshop chapter.
