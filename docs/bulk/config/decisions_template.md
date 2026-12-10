# Decision log: <run_id>

One line per choice that changed the analysis, newest first. Keep it next to
config.sh; it is the answer to "why is it set like that?" a year from now and
the backbone of the methods section. Format: date · who · setting or step ·
what was chosen · why (evidence: file or figure) · what was rejected.

| Date | Who | Setting / step | Chosen | Why (evidence) | Rejected |
|---|---|---|---|---|---|
| 2026-01-15 | HH | CLUSTER_RES | 0.8 | sweep 0.3–1.2: 0.8 first separates neural crest from mesenchyme (sweeps/CLUSTER_RES_0.8/05_integrate/umap.pdf) | 0.5 merged them; 1.2 split by sample |
| 2026-01-12 | HH | QC_MAX_MITO | 10 | mito distribution bimodal, trough at 9 % (03_qc/qc_violin.pdf) | 5 (lost half of cardiomyocytes) |
