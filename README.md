# Cresko Lab scRNA-seq Pipeline

Production single-cell RNA-seq pipeline for the Cresko Laboratory (University
of Oregon): one Illumina lane of 10x FASTQs from GC3F → Cell Ranger counts →
QC / integration / clustering / annotation → pseudobulk DE → differential
abundance → WGCNA → trajectories → RNA velocity → eggNOG GO enrichment, all
on the Talapas2 HPC cluster. Built for **non-model species** (*Daphnia
lumholtzi*, *Gasterosteus aculeatus*, *Syngnathus scovelli*) and configured
per run through one file.

**📖 Documentation site:** rendered from this repo — start at the home page,
then the **Run Guide** (also available as PDF) and **Steps & Scripts**.

## Using the pipeline

Clone the repo onto Talapas, edit `config/config.sh` and
`config/samples.tsv`, build the conda environments from `envs/`, then:

```bash
cd scripts
./00_stage_check.sh     # verify the FASTQ delivery
./submit_all.sh         # the whole chain, dependency-ordered
```

Open `analysis/run_report.html` when it finishes. Full instructions:
`RUN_GUIDE.qmd` (or the rendered site).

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
Steps.qmd         per-step descriptions + script downloads
Reference.qmd     per-step inputs/outputs/checkpoints + data-flow diagram
Config.qmd        every config.sh variable: default, readers, rerun point
Troubleshooting.qmd  rerun recipes, resuming failed chains, gotchas
guides/           one guide page per script (RNA 00-14, ATAC A01-A08, J01)
learn/            background: glossary, concepts, Talapas, conda, methods,
                  GEO deposit, cheat sheets
_variables.yml    site variables (workshop URL used by the guides)
report.qmd        per-run report template (NOT rendered into the site;
                  rendered on Talapas by scripts/render_report.sbatch)
custom.scss       lab accent colors over the cerulean theme
styles.css        house callout styles
config/           config.sh + samples.tsv (edit per run); samples_atac.tsv
                  for scATAC; geo_metadata_template.tsv for GEO deposits
envs/             conda recipes (R, Python, eggNOG, ATAC)
scripts/          numbered pipeline steps 00-14 + orchestration (submit_all.sh);
                  scATAC track A01-A08 + submit_atac.sh, run_ATAC_steps.sbatch,
                  wf_atac.R; RNA+ATAC join J01 (join_rna_atac.sbatch)
logs/             SLURM job logs (contents git-ignored)
```

Lineage: the analytical backbone follows the lab's
[scRNA-seq workshop](https://github.com/wcresko/scRNAseq_tutorial); the
Steps page maps every script to its workshop module.
