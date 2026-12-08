# Species presets

One file per species the lab works on. `config/config.sh` sources
`presets/${SPECIES_PRESET}.sh` as its **last** step when `SPECIES_PRESET` is
set, so a preset overrides the species, reference, QC, mito, cell-cycle,
ortholog and motif values and leaves everything else (paths, SLURM, design,
optional steps) to config.sh.

```bash
# in config/config.sh
export SPECIES_PRESET=stickleback
```

A preset is scaffolding, not a validated setting: every value marked
`# VERIFY` in a preset was filled from the genome annotation's naming
conventions and must be checked against the actual GTF with
`tools/find_mito_genes.sh` and the QC plots of step 03 before the first
real run. Once a run is accepted, record the expected cell and cluster
counts in the preset's trailing comment and in `validate/expected/`.

Adding a species: copy `daphnia_lumholtzi.sh`, change every line, run
`scripts/00_stage_check.sh` (it prints the preset name and checks the
paths), then `scripts/preflight.sh`.
