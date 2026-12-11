# Contributing to the lab RNA-seq and ATAC-seq pipeline

Full version with examples: the site's **Learn → Contributing** page
(`learn/contributing.qmd`). The short form:

1. **Branch, don't push to main.** `git checkout -b <your-initials>/<what>`.
   Open a pull request; one other lab member reads it.
2. **A step is a script plus a step page.** New step: copy
   `scripts/templates/step_template.R`, add it to `run_R_steps.sbatch`
   (checkpoint map + steps list), write `guides/<step>.qmd` from
   `guides/_template.qmd` (including its *Exactly what it reads, writes and
   checks* section), add a row to the step table of its hub (`sc_steps.qmd`
   or `bulk_steps.qmd`) and the checkpoint table in `Troubleshooting.qmd`, an
   entry in the SC Steps or Bulk Steps menu (`_quarto-sc.yml` or
   `_quarto-bulk.yml`), and a row in `config/crosswalk.tsv`. A page name
   starting with `B` or `BA` belongs to the bulk site, any other step page to
   the single-cell site (the render lists and `tools/crosslink.lua` follow
   that rule).
3. **Every new config variable** goes in `config/config.sh` with a comment
   AND a row in `config/config_doc_notes.tsv`; `python3 tools/config_doc.py`
   writes the Config Reference tables.
4. **Results change → bump VERSION (MINOR), `_variables.yml`, the
   `cresko2026pipeline` version in `references.bib`, and add a CHANGELOG entry.**
   Docs/bug fixes → PATCH.
5. **Test before merging:** `bash scripts/preflight.sh` (syntax of every
   shell/R/Python file, config variables, rerun recipes, download links),
   `bash tools/render_all.sh` for the sites (never a plain `quarto render`),
   and a `TEST_MODE=1` run on Talapas for
   anything touching a step. Re-run `validate/validate_run.sh` on the test
   data for changes that alter results.
6. **Style:** 2-space indent, `snake_case`, `msg()` for log lines, every
   output through `write_tsv()` / `save_plot()`, never hard-code a path.
7. **Every step answers `--help`** from its header comment, so keep the
   header (purpose, In/Out, Config) current; the template shows the form.
8. **Do not commit** run outputs, `.rds`, `.h5ad`, logs, or `.DS_Store`.
