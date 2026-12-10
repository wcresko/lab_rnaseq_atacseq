# Contributing to the lab scRNA-seq workflow

Full version with examples: the site's **Learn → Contributing** page
(`learn/contributing.qmd`). The short form:

1. **Branch, don't push to main.** `git checkout -b <your-initials>/<what>`.
   Open a pull request; one other lab member reads it.
2. **A step is a script plus a step page.** New step: copy
   `scripts/templates/step_template.R`, add it to `run_R_steps.sbatch`
   (checkpoint map + steps list), write `guides/<step>.qmd` from
   `guides/_template.qmd` (including its *Exactly what it reads, writes and
   checks* section), add a row to the step table and the checkpoint table in
   `Steps.qmd`, and an entry in the Steps menu of `_quarto.yml`.
3. **Every new config variable** goes in `config/config.sh` with a comment
   AND in `Config.qmd` (default, read by, rerun from).
4. **Results change → bump VERSION (MINOR), `_variables.yml`, the
   `cresko2026pipeline` version in `references.bib`, and add a CHANGELOG entry.**
   Docs/bug fixes → PATCH.
5. **Test before merging:** `bash scripts/preflight.sh` (syntax of every
   shell/R/Python file, config variables, rerun recipes, download links),
   `quarto render` for the site, and a `TEST_MODE=1` run on Talapas for
   anything touching a step. Re-run `validate/validate_run.sh` on the test
   data for changes that alter results.
6. **Style:** 2-space indent, `snake_case`, `msg()` for log lines, every
   output through `write_tsv()` / `save_plot()`, never hard-code a path.
7. **Every step answers `--help`** from its header comment, so keep the
   header (purpose, In/Out, Config) current; the template shows the form.
8. **Do not commit** run outputs, `.rds`, `.h5ad`, logs, or `.DS_Store`.
