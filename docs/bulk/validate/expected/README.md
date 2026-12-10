# Expected results for the validated test run

`ranges.tsv` holds the acceptance ranges `validate_run.sh` checks. The numbers
here are **initial estimates** from the 10x PBMC 1k (v3) and 500-nucleus ATAC
data set descriptions; they have not yet been produced by this workflow on
Talapas. On the first run that a lab member reviews and accepts:

1. Copy the real values from `qc_summary.tsv`, `cluster_by_sample_counts.tsv`
   and `resolution_sweep.tsv` into this folder (`qc_summary.tsv`,
   `cluster_by_sample_counts.tsv`), and tighten `ranges.tsv` to +/-20 % of them.
2. Record the date, pipeline VERSION, Cell Ranger version and env lock files in
   `CHANGELOG.md` under "Validated runs".
3. Commit. From then on, any change to the scripts is checked by re-running the
   test data and `validate_run.sh` (see the Validated runs page of the site).
