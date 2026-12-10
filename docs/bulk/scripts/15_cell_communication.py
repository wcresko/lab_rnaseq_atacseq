#!/usr/bin/env python
"""15_cell_communication.py - ligand-receptor cell-cell communication with LIANA+.

In plain words:
  Asks which cell types may be signalling to which, by scoring pairs of ligands
  and receptors expressed in sender and receiver cell types. The databases are
  human, so the species' genes are mapped through orthologs first.

Runs from 15_cell_communication.sbatch when LIANA=1 in config.sh.
In:  ${DATA}/10_for_velocity.h5ad (normalised counts + celltype from 06/10)
     ${ORTHOLOG_TABLE} with columns gene (this species) and human
Out: ${OUT}/15_communication/  liana_results.tsv (all ligand-receptor pairs,
     ranked by the aggregate 'magnitude_rank'), top_interactions.pdf dotplot,
     per-condition tables when 'condition' is present.

Why orthologs: every curated ligand-receptor resource (CellPhoneDB, CellChatDB,
consensus) is in human symbols. We map our species' genes to their human
ortholog through the eggNOG/OrthoFinder table (tools/make_ortholog_table.R),
run LIANA on the human-named matrix, and report both names. Genes without a
1:1 human ortholog are not tested; the fraction lost is written to the log.
Reference: Dimitrov et al. 2024 (LIANA+), Nat Cell Biol.
"""
import sys
if any(x in ("--help", "-h") for x in sys.argv[1:]):
    # print this header (purpose, inputs, outputs, config variables) and exit
    _hdr = [l[2:] if l.startswith("# ") else l[1:] for l in open(__file__).read().splitlines() if l.startswith("#")] if __doc__ is None else [__doc__]
    print("\n".join(_hdr)); print("\nConfig: config/config.sh  |  Docs: Config.qmd, Reference.qmd, guides/"); sys.exit(0)
import os, sys
import pandas as pd
import scanpy as sc
import random, numpy as np
SEED = int(os.environ.get("SEED", "20260101")); random.seed(SEED); np.random.seed(SEED)   # config.sh SEED

def ev(k, d=""):  return os.environ.get(k, d) or d
DATA, OUT = ev("DATA"), ev("OUT")
od = os.path.join(OUT, "15_communication"); os.makedirs(od, exist_ok=True)
orth_path = ev("ORTHOLOG_TABLE")
if not orth_path or not os.path.exists(orth_path):
    sys.exit("LIANA=1 but ORTHOLOG_TABLE is unset or missing - run tools/make_ortholog_table.R")
try:
    import liana as li
except ImportError:
    sys.exit("liana is not installed in the Python env (envs/environment_python.yml)")

ad = sc.read_h5ad(os.path.join(DATA, "10_for_velocity.h5ad"))
print(f"loaded {ad.n_obs} cells x {ad.n_vars} genes")
if "celltype" not in ad.obs: sys.exit("no 'celltype' column in obs")
# normalised expression: the h5ad carries raw counts in X (sceasy); normalise
sc.pp.normalize_total(ad, target_sum=1e4); sc.pp.log1p(ad)

orth = pd.read_csv(orth_path, sep="\t", dtype=str)
if "human" not in orth.columns: sys.exit("ORTHOLOG_TABLE needs a 'human' column")
orth = orth.dropna(subset=["human"]).drop_duplicates("gene").drop_duplicates("human")
m = orth.set_index("gene")["human"]
keep = ad.var_names.isin(m.index)
print(f"{keep.sum()} of {ad.n_vars} genes have a 1:1 human ortholog ({100*keep.mean():.1f}%)")
ad = ad[:, keep].copy()
ad.var["species_gene"] = ad.var_names
ad.var_names = m.loc[ad.var_names].values
ad.var_names_make_unique()

resource = ev("LIANA_RESOURCE", "consensus")
def run(adata, tag):
    li.mt.rank_aggregate(adata, groupby="celltype", resource_name=resource,
                         expr_prop=0.1, n_perms=1000, use_raw=False, verbose=False)
    res = adata.uns["liana_res"].copy()
    back = ad.var.set_index(ad.var_names)["species_gene"]
    res["ligand_species"] = res["ligand_complex"].map(lambda x: "_".join(back.get(g, g) for g in x.split("_")))
    res["receptor_species"] = res["receptor_complex"].map(lambda x: "_".join(back.get(g, g) for g in x.split("_")))
    res = res.sort_values("magnitude_rank")
    res.to_csv(os.path.join(od, f"liana_results{tag}.tsv"), sep="\t", index=False)
    try:
        p = li.pl.dotplot(adata=adata, colour="magnitude_rank", size="specificity_rank",
                          inverse_colour=True, inverse_size=True, top_n=25,
                          orderby="magnitude_rank", orderby_ascending=True, figure_size=(12, 8))
        p.save(os.path.join(od, f"top_interactions{tag}.pdf"), verbose=False)
    except Exception as e:
        print("dotplot skipped:", e)
    return res

res = run(ad, "")
summ = (res[res["magnitude_rank"] < 0.05].groupby(["source", "target"]).size()
        .reset_index(name="n_interactions").sort_values("n_interactions", ascending=False))
summ.to_csv(os.path.join(od, "interactions_per_pair.tsv"), sep="\t", index=False)
if "condition" in ad.obs:
    for cond in ad.obs["condition"].unique():
        sub = ad[ad.obs["condition"] == cond].copy()
        if sub.obs["celltype"].nunique() >= 2: run(sub, f"_{cond}")
with open(os.path.join(od, "liana_settings_used.txt"), "w") as fh:
    fh.write(f"resource={resource}\ngenes_mapped={ad.n_vars}\nliana_version={li.__version__}\n")
print("wrote", od)
