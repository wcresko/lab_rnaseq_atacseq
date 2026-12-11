# What remains before v1.0

Written 2026-12-08 at pipeline 0.9.0, after the 36 audit items, the deep
audit and the from-the-desk items (LICENSE, citation entry, templates,
`SB_OPTS`/`SLURM_MAIL`, stage-check config checks, glossary and reading
additions, `preflight.sh`, `--help`, species presets, `compare_runs.R`)
were put in the working tree. Everything below needs Bill, the Mac or
Talapas. In the order to do them. Tick items off here and in the
CHANGELOG as they land.

## 0.11 additions (written 2026-12-09 after deep audit #4)

The items below came out of the fourth audit and the bulk tracks. They sit
in front of the older list because the older items 1 to 6 (render, preflight,
commit, tag, push, workshop URL) are now routine per release. Tick them off
here and in the CHANGELOG.

### On Talapas, one session

- **Build the bulk environment**: `conda env create --solver=libmamba -f envs/environment_bulk.yml`, then `bash envs/make_lockfiles.sh`. If `genrich`, `macs3` or `picard` fail to resolve, note the fix in the header comment of the env file.
- **GitHub-only R packages** the options need: `immunogenomics/lisi` (LISI mixing metric), `xuranw/MuSiC` (B07), `Danko-Lab/BayesPrism` (B07 alternative), `digitalcytometry/cytotrace2` (CytoTRACE), GENESPACE (`jtlovell/GENESPACE`, needs MCScanX and OrthoFinder on PATH). The commands are in the header of `envs/environment_r.yml`.
- **Test-run the four tracks** on the validation sets: `bash validate/fetch_test_data.sh <dest> all` (10x PBMC 1k for RNA, 10x 500-nucleus ATAC, nf-core yeast sets for both bulk tracks), then `validate/validate_run.sh rna|atac|bulk|bulk_atac`. Nothing past Cell Ranger has run on Talapas yet; expect small fixes in A03–A09 and B/BA steps. Record each accepted run in `learn/validated_runs.qmd` and tighten `validate/expected/ranges.tsv`.
- **Fill the resources table** on the Steps page (`#resources`: typical wall time and disk per job) and the worked example (`tools/worked_example_fill.sh <WORK>`) from those runs.

### Decisions for Bill

- **`ATAC_BULK_PEAKS` default**: `macs3` (consensus, same caller as A05) or `genrich` (what Healey 2026 used). Currently `macs3`; `both` runs both.
- **`DE_METHOD` default**: `deseq2` (current) or `edger`. The tables are identical in shape either way.
- **The extended stickleback annotation (Iso-Seq GTF)**: record its location in `config/presets/stickleback.sh` (`STICKLEBACK_ISOSEQ_GTF`, placeholder now) and in `learn/species/stickleback.qmd`.
- **A rendered-site check**: open the live site once after each push; the Run Guide and the separate job pages now redirect to Steps and the launch pages (aliases), so old bookmarks should land.

### Per release, now routine

- `python3 tools/config_doc.py` whenever `config.sh` changes (preflight fails otherwise); `bash scripts/preflight.sh`; `bash tools/render_all.sh` (never a plain `quarto render`); commit; tag; push with tags; keep `VERSION`, `_variables.yml` and the `version` field of `cresko2026pipeline` in `references.bib` in step.

## On the Mac, each release

Items 1 to 6 of the first version of this list (render, preflight, commit,
tag, push, workshop URL) are now the routine under *Per release* above;
the pipeline is cited with the `cresko2026pipeline` entry in
`references.bib` (no CITATION.cff or Zenodo DOI, by decision).

## On Talapas, one session

- **Build the bulk environment**: `conda env create --solver=libmamba -f envs/environment_bulk.yml`, then `bash envs/make_lockfiles.sh`. If `genrich`, `macs3` or `picard` fail to resolve, note the fix in the header comment of the env file.
- **GitHub-only R packages** the options need: `immunogenomics/lisi` (LISI mixing metric), `xuranw/MuSiC` (B07), `Danko-Lab/BayesPrism` (B07 alternative), `digitalcytometry/cytotrace2` (CytoTRACE), GENESPACE (`jtlovell/GENESPACE`, needs MCScanX and OrthoFinder on PATH). The commands are in the header of `envs/environment_r.yml`.
- **Test-run the four tracks** on the validation sets: `bash validate/fetch_test_data.sh <dest> all` (10x PBMC 1k for RNA, 10x 500-nucleus ATAC, nf-core yeast sets for both bulk tracks), then `validate/validate_run.sh rna|atac|bulk|bulk_atac`. Nothing past Cell Ranger has run on Talapas yet; expect small fixes in A03–A09 and B/BA steps. Record each accepted run in `learn/validated_runs.qmd` and tighten `validate/expected/ranges.tsv`.
- **Fill the resources table** on the Steps page (`#resources`: typical wall time and disk per job) and the worked example (`tools/worked_example_fill.sh <WORK>`) from those runs.

### Decisions for Bill

- **`ATAC_BULK_PEAKS` default**: `macs3` (consensus, same caller as A05) or `genrich` (what Healey 2026 used). Currently `macs3`; `both` runs both.
- **`DE_METHOD` default**: `deseq2` (current) or `edger`. The tables are identical in shape either way.
- **The extended stickleback annotation (Iso-Seq GTF)**: record its location in `config/presets/stickleback.sh` (`STICKLEBACK_ISOSEQ_GTF`, placeholder now) and in `learn/species/stickleback.qmd`.
- **A rendered-site check**: open the live site once after each push; the Run Guide and the separate job pages now redirect to Steps and the launch pages (aliases), so old bookmarks should land.

### Per release, now routine

- `python3 tools/config_doc.py` whenever `config.sh` changes (preflight fails otherwise); `bash scripts/preflight.sh`; `bash tools/render_all.sh` (never a plain `quarto render`); commit; tag; push with tags; keep `VERSION`, `_variables.yml` and the `version` field of `cresko2026pipeline` in `references.bib` in step.

## On the Mac, today

1. **Render the site.** From the repo root: `quarto render`. Expect no
   warnings; `docs/` is tracked and must be current before the push.
2. **Run the preflight.** `bash scripts/preflight.sh` (now also checks R
   syntax, since R is on the Mac). Fix anything it reports.
3. **Commit and tag 0.9.0.** One commit, message
   `0.9.0: audit items 1-36, deep audit, pre-1.0 scaffolding`, then
   `git tag -a v0.9.0 -m "0.9.0: first complete draft of all tracks"`.
   Keep `.DS_Store` and `To_parasitize/` out (both are git-ignored; if an
   earlier commit recorded `To_parasitize` as a gitlink, `git rm --cached
   To_parasitize` first).
4. **Push with tags.** `git push && git push --tags`. Check that GitHub
   Pages serves the new site.
5. **Verify the workshop URL** in `_variables.yml` by opening one guide's
   "Go deeper" link on the live site.
6. **Citation:** the pipeline is cited with the `cresko2026pipeline`
   BibTeX entry in `references.bib` (Methods page → How to cite); no
   CITATION.cff or Zenodo DOI, by decision. Keep the entry's `version`
   in step with `VERSION` at each release.

## On Talapas, one session

7. **Build the environments** with the new pins:
   `conda env create -f envs/environment_r.yml` (and `_python`, `_atac`,
   `_samap`), the GitHub-only R packages listed at the top of
   `environment_r.yml`, then `bash envs/make_lockfiles.sh` and commit the
   lock files. If `r-speckle`, `r-tradeseq`, `r-apeglm`, `r-universalmotif`
   or `pip liana` fail to resolve, note the fix in the header comment of the
   env file and in the CHANGELOG.
8. **Set `SLURM_MAIL`** in `config/config.sh` to your address, so the
   validation run reports failures.
9. **Fetch the validation data:** `bash validate/fetch_test_data.sh`.
10. **Run the RNA validation:** copy `validate/config_test.sh` values into a
    fresh `WORK`, `./00_stage_check.sh`, `./submit_all.sh`, then
    `bash validate/validate_run.sh rna`. This is the first execution of
    steps 03 to 16: expect small bugs in R code that has only been
    parse-checked. Fix, rerun from the failed checkpoint
    (Troubleshooting → rerun recipes), repeat until green.
11. **Run the ATAC validation:** `./00_stage_check.sh atac`,
    `./submit_atac.sh`, `bash validate/validate_run.sh atac`. Then J01 by
    hand (`sbatch ${SB_OPTS} join_rna_atac.sbatch`).
12. **Turn on the optional steps once** on the validation data
    (`HDWGCNA=1`, `TRADESEQ=1`, `LIANA=1`, `ATAC_PEAKS=macs3`,
    `ATAC_DOUBLET_METHOD=both`) and rerun from the affected checkpoints.
    SAMap (16) and J02 need a second species or Multiome data: run them on
    the first real Daphnia + stickleback pair instead.
13. **Check the run report** rendered (`analysis/run_report.html`) and
    that every section shows numbers, not "not run".
14. **Record the numbers:** cells after QC, clusters, DE genes, runtimes
    from `sacct`, into `validate/expected/ranges.tsv`,
    `learn/worked_example.qmd` (replace every *tbd*), and the
    accepted-run comment of `config/presets/daphnia_lumholtzi.sh`.
15. **Size the heavy steps** from `sacct --format=JobName,MaxRSS,Elapsed`:
    set `--mem` and `--time` per step where 128G/24h is wrong (SCTransform,
    MACS3, tradeSeq, hdWGCNA) and note them on each step page (`guides/<step>.qmd`, the *Exactly what it reads, writes and checks* section).
16. **Build the containers once** (`bash containers/build_containers.sh`),
    set `R_CONTAINER` in a test run, confirm `run_r()` works and settle the
    `RETICULATE_PYTHON` caveat in `learn/environments.qmd#containers`.

## Species preparation (Daphnia first, after step 13 has run)

17. `tools/make_ortholog_table.R` from the eggNOG output → `ORTHOLOG_TABLE`.
18. `tools/make_cc_genes.R` → `CC_GENES_TSV`.
19. `tools/find_mito_genes.sh` on the GTF → `MITO_GENES_FILE` or
    `MITO_PATTERN`; replace every `# VERIFY` in
    `config/presets/daphnia_lumholtzi.sh`.
20. Download CIS-BP for *Daphnia pulex*, convert with
    `tools/cisbp_to_pfm.R`, store under `config/motifs/` with a README
    giving version and date; set `ATAC_MOTIF_SOURCE=cisbp` in the preset.
21. Same three tools for stickleback and pipefish when their runs start;
    their presets carry `# VERIFY` marks on every guessed value.

## Decisions, then 1.0.0

22. **Release defaults.** Pick and set in `config.sh`: `QC_MODE`
    (recommend `mad`), `NORM_METHOD` (recommend `lognorm`), `ATAC_PEAKS`
    (recommend `macs3`), `INTEGRATION_METRIC` and `RES_SWEEP` (recommend
    both on). The Config Reference follows from `config.sh` (`python3 tools/config_doc.py`).
23. **GitHub Pages by Actions (optional).** Add
    `.github/workflows/publish.yml` (quarto-actions/setup, render, deploy
    to Pages) and untrack `docs/`, so the site can never lag the sources.
    Until then, `bash tools/render_all.sh` is part of every push.
24. **Bump to 1.0.0:** `VERSION`, `_variables.yml`, the `version` field
    of `cresko2026pipeline` in `references.bib`, CHANGELOG entry "first
    validated run", commit, tag `v1.0.0`, push, release on GitHub.

## Later (from the suggestions list, not blocking 1.0)

- ShinyCell serving guide; onboarding screencast; spatial-site cross-link;
  monthly re-validation note after any env rebuild; retire `docs/` copies
  once Actions builds the site.
