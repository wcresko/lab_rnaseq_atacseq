#!/usr/bin/env python
# 18_grn.py - pySCENIC regulons from the analysed object (GRN_METHOD=scenic)
#
# In plain words:
#   Three pySCENIC commands in a row: grn (which TFs co-vary with which genes,
#   GRNBoost2), ctx (keep the targets whose promoters carry the TF's motif, from
#   the cisTarget rankings of a model species) and aucell (how active each
#   regulon is in every cell). The cell-type mean of the AUCell matrix is the
#   regulon activity table.
#
# In:  ${DATA}/10_for_velocity.h5ad (counts + celltype), GRN_TF_LIST (one TF symbol per
#      line), GRN_RANKING_DB (one or more .feather, comma-separated), GRN_MOTIF_ANNOT (.tbl)
# Out: ${OUT}/18_grn/{adjacencies.tsv, regulons.csv, auc_mtx.tsv,
#      regulon_activity_by_celltype.tsv, regulon_specificity.tsv}
# Gene names must match the ranking database's species (tools/rename_matrix.R).
import os, sys, subprocess
import random, numpy as np, pandas as pd
import scanpy as sc
import loompy
SEED = int(os.environ.get("SEED", "20260101")); random.seed(SEED); np.random.seed(SEED)

if "--help" in sys.argv:
    print(open(__file__).read().split("import os")[0]); sys.exit(0)
WORK = os.environ["WORK"]
DATA = os.environ.get("DATA", f"{WORK}/analysis/data")
OUT  = os.environ.get("OUT",  f"{WORK}/analysis/output")
od = f"{OUT}/18_grn"; os.makedirs(od, exist_ok=True)
tfs = os.environ.get("GRN_TF_LIST", ""); dbs = os.environ.get("GRN_RANKING_DB", ""); ann = os.environ.get("GRN_MOTIF_ANNOT", "")
for k, v in [("GRN_TF_LIST", tfs), ("GRN_MOTIF_ANNOT", ann)]:
    assert v and os.path.exists(v), f"{k} must point to a file (cisTarget resources: https://resources.aertslab.org/cistarget/)"
dbs = [d for d in dbs.split(",") if d]; assert dbs and all(os.path.exists(d) for d in dbs), "GRN_RANKING_DB: comma-separated .feather files"
n_jobs = int(os.environ.get("SLURM_CPUS_PER_TASK", "8"))
max_cells = int(os.environ.get("GRN_MAX_CELLS", "20000"))

adata = sc.read_h5ad(f"{DATA}/10_for_velocity.h5ad")
if adata.n_obs > max_cells:
    idx = np.random.choice(adata.n_obs, max_cells, replace=False); adata = adata[idx].copy()
    print(f"subsampled to {max_cells} cells (GRN_MAX_CELLS)")
X = adata.layers["counts"] if "counts" in adata.layers else adata.X
loom = f"{od}/expression.loom"
loompy.create(loom, X.T.tocsc() if hasattr(X, "tocsc") else np.asarray(X).T,
              {"Gene": np.array(adata.var_names)}, {"CellID": np.array(adata.obs_names)})
print(f"==== pyscenic grn on {adata.n_obs} cells x {adata.n_vars} genes ====")
subprocess.run(["pyscenic", "grn", loom, tfs, "-o", f"{od}/adjacencies.tsv", "--num_workers", str(n_jobs), "--seed", str(SEED)], check=True)
print("==== pyscenic ctx ====")
subprocess.run(["pyscenic", "ctx", f"{od}/adjacencies.tsv", *dbs, "--annotations_fname", ann, "--expression_mtx_fname", loom,
                "--output", f"{od}/regulons.csv", "--num_workers", str(n_jobs), "--mask_dropouts"], check=True)
print("==== pyscenic aucell ====")
subprocess.run(["pyscenic", "aucell", loom, f"{od}/regulons.csv", "--output", f"{od}/auc_mtx.csv", "--num_workers", str(n_jobs), "--seed", str(SEED)], check=True)
auc = pd.read_csv(f"{od}/auc_mtx.csv", index_col=0)
auc.to_csv(f"{od}/auc_mtx.tsv", sep="\t")
ct = adata.obs["celltype"] if "celltype" in adata.obs else adata.obs.iloc[:, 0]
act = auc.groupby(ct.reindex(auc.index).values).mean()
act.T.to_csv(f"{od}/regulon_activity_by_celltype.tsv", sep="\t")
# regulon specificity score (Suo 2018): Jensen-Shannon based, per cell type
def rss(auc, labels):
    from scipy.spatial.distance import jensenshannon
    out = {}
    for lab in sorted(set(labels)):
        ind = (np.array(labels) == lab).astype(float); ind /= ind.sum()
        out[lab] = {r: 1 - jensenshannon(auc[r].values / max(auc[r].sum(), 1e-12), ind) for r in auc.columns}
    return pd.DataFrame(out)
try:
    rss(auc, ct.reindex(auc.index).values).to_csv(f"{od}/regulon_specificity.tsv", sep="\t")
except Exception as e:
    print("RSS skipped:", e)
print(f"==== wrote {od}/regulon_activity_by_celltype.tsv ({auc.shape[1]} regulons) ====")
