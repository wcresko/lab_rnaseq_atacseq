# Cresko Lab scRNA-seq Pipeline

Production single-cell RNA-seq pipeline for the Cresko Laboratory (University
of Oregon): one Illumina lane of 10x FASTQs from GC3F → Cell Ranger counts →
QC / integration / clustering / annotation → pseudobulk DE → differential
abundance → WGCNA → trajectories → RNA velocity → eggNOG GO enrichment, all
on the Talapas2 HPC cluster. Built for **non-model species** (*Daphnia
lumholtzi*, *Gasterosteus aculeatus*, *Syngnathus scovelli*) and configured
per run through one file.

**📖 Documentation site:** rendered from this repo — start at the home page,
then the **Run Guide** (also available as PDF) and **Steps** (all steps on one page).

## Using the pipeline

Clone the repo onto Talapas, edit `config/config.sh` and
`config/samples.tsv`, build the conda environments from `envs/`, then:

```bash
cd scripts
./00_stage_check.sh     # verify the FASTQ delivery
./submit_all.sh         # the whole chain, dependency-ordered
```

Open `analysis/run_report.html` when it finishes. Full instructions:
`RUN_GUIDE.qmd` (or the rendered site). New analysis: `bash tools/new_project.sh <name>`.
Version: see `VERSION` and `CHANGELOG.md`; contributing: `CONTRIBUTING.md`.
Cite the pipeline with the `cresko2026pipeline` entry in `references.bib`
(see the site's Methods page), giving the version from your run's
`provenance/pipeline_version.txt`.

## Building the website

The site is a plain Quarto website; `docs/` is the publish directory.

```bash
quarto render          # builds docs/ (html site + the Run Guide PDF)
git add docs && git commit -m "render site" && git push
```

GitHub Pages setup (once): repo **Settings → Pages → Deploy from a branch →
`main` / `docs`**. The `.nojekyll` file is copied into `docs/` automatically
on every render. The Run Guide's PDF build requires a LaTeX installation
(`quarto install tinytex` if you don't have one).

## Layout

```
_quarto.yml       site config (render list, nav, theme)
index.qmd         home page
RUN_GUIDE.qmd     the manual (renders to html + pdf)
Steps.qmd         all steps on one page: what each does, step page, workshop
                  chapter, script download; data-flow diagrams; checkpoints
Config.qmd        every config.sh variable: default, readers, rerun point
Troubleshooting.qmd  rerun recipes, resuming failed chains, gotchas
guides/           one step page per script (RNA 00-16, ATAC A01-A09, J01, J02,
                  tools), plus _template.qmd for new step pages
learn/            background: onboarding, concepts, glossary, file formats,
                  reading list, design, which analysis, data management,
                  worked example, ATAC alternatives, Talapas, conda, Git,
                  containers, practice path, sample sheet, methods, GEO,
                  cheat sheets, help, validated runs, contributing, changelog
VERSION           pipeline version (also _variables.yml); CHANGELOG.md; CONTRIBUTING.md;
                  LICENSE (MIT); TODO_v1.0.md (what remains before 1.0)
.github/          pull-request and issue templates
images/diagrams/  SVG diagrams from the lab workshop, used in Learn and guides
references.bib    bibliography (workshop + pipeline); cite with [@key]
_variables.yml    site variables (workshop URL used by the guides)
report.qmd        per-run report template (NOT rendered into the site;
                  rendered on Talapas by scripts/render_report.sbatch)
custom.scss       lab accent colors over the cerulean theme
styles.css        house callout styles
config/           config.sh + samples.tsv (edit per run); presets/ (one file
                  per lab species, SPECIES_PRESET); samples_atac.tsv,
                  samples_multiome.tsv; annotation_log_template.tsv;
                  mito_genes/; geo_metadata_template.tsv for GEO deposits
envs/             conda recipes (R, Python, eggNOG, ATAC, SAMap) + make_lockfiles.sh
scripts/          numbered pipeline steps 00-14 (+ optional 09b, 10b, 15, 16) and
                  orchestration (submit_all.sh, run_R_steps.sbatch); scATAC track
                  A01-A09 + submit_atac.sh, run_ATAC_steps.sbatch, wf_atac.R;
                  joins J01 (join_rna_atac.sbatch) and J02 (join_multiome.sbatch);
                  templates/step_template.R; preflight.sh (static checks)
tools/            helpers run by hand: ortholog table, cell-cycle genes, mito
                  genes, sub-clustering, ShinyCell, GeneExt, CIS-BP, SAMap BLAST,
                  cross-run integration, compare_runs.R, new_project.sh
validate/         test-data download, test config, acceptance check, expected/
containers/       Apptainer definitions (r, atac, python) + build script
logs/             SLURM job logs (contents git-ignored)
```

Lineage: the analytical backbone follows the lab's
[scRNA-seq workshop](https://github.com/wcresko/scRNAseq_tutorial); the
Steps page maps every script to its workshop module.
