## What changed

<!-- One paragraph. Link the issue if there is one. -->

## Kind of change

- [ ] Documentation or site only (PATCH)
- [ ] Bug fix that does not change results (PATCH)
- [ ] New step, new option, or changed default: results change (MINOR)

## Checklist (from CONTRIBUTING.md)

- [ ] `scripts/preflight.sh` passes
- [ ] New config variables are in `config/config.sh` AND `Config.qmd`
- [ ] New step: `run_R_steps.sbatch` (checkpoint map + steps list), `Steps.qmd`, `Reference.qmd`, `guides/<step>.qmd`, `guides/index.qmd`, `_quarto.yml`
- [ ] `quarto render` is clean
- [ ] `TEST_MODE=1` run on Talapas for anything touching a step
- [ ] `validate/validate_run.sh` re-run if results change
- [ ] `VERSION` bumped and `CHANGELOG.md` entry added
- [ ] No run outputs, `.rds`, `.h5ad`, logs or `.DS_Store` committed
