## What changed

<!-- One paragraph. Link the issue if there is one. -->

## Kind of change

- [ ] Documentation or site only (PATCH)
- [ ] Bug fix that does not change results (PATCH)
- [ ] New step, new option, or changed default: results change (MINOR)

## Checklist (from CONTRIBUTING.md)

- [ ] `scripts/preflight.sh` passes
- [ ] New config variables are in `config/config.sh` AND `config/config_doc_notes.tsv`
- [ ] New step: its `run_*_steps.sbatch` (checkpoint map + steps list), `guides/<step>.qmd`, the hub table (`sc_steps.qmd` or `bulk_steps.qmd`), the checkpoint table in `Troubleshooting.qmd`, the menu in `_quarto-sc.yml` or `_quarto-bulk.yml`, a row in `config/crosswalk.tsv`
- [ ] `bash tools/render_all.sh` is clean (both sites, redirects, link check)
- [ ] `TEST_MODE=1` run on Talapas for anything touching a step
- [ ] `validate/validate_run.sh` re-run if results change
- [ ] `VERSION` bumped and `CHANGELOG.md` entry added
- [ ] No run outputs, `.rds`, `.h5ad`, logs or `.DS_Store` committed
