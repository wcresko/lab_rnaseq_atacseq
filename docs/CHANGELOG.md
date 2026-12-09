# Changelog

All changes that alter results get an entry and a version bump. Tag the repo
at each version (`git tag -a v0.9.0 -m "..."`; `git push --tags`). The version
in `VERSION` is written into every run's `provenance/` folder and the run
report, so a methods section can cite it.

Versioning: MAJOR.MINOR.PATCH. MINOR for new steps or changed defaults
(results change), PATCH for documentation and bug fixes that do not change
results. v1.0.0 is reserved for the first validated run (see Validated runs).

## [Unreleased]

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
