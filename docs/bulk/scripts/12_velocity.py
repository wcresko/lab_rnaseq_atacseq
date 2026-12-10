# 12_velocity.py — scVelo RNA velocity. (Module 15, Python half.)
#
# In plain words:
#   RNA velocity: combines the analysed cells with the spliced and unspliced
#   counts and estimates where each cell is heading, drawn as arrows on the
#   UMAP. Treat the arrows as a hypothesis to confirm with other evidence, not a
#   result on their own.
#
# In:  ${DATA}/10_for_velocity.h5ad  +  ${COUNTS}/<sample>/velocyto/*.loom
# Out: ${OUT}/12_velocity/ figures + adata_velocity.h5ad
#
# VELOCITY_MODE (config.sh): stochastic (default, fast) or dynamical (fits the
# full splicing kinetics per gene with recover_dynamics; slower and better for
# a final analysis; also gives latent_time). Bergen et al. 2020.
#
# Cell-name convention: 03 renamed cells "<sample>_<barcode>"; loom cells
# arrive as "<sample>:<barcode>x" and are converted to the same form here, so
# scv.utils.merge can align them.

import sys
if any(x in ("--help", "-h") for x in sys.argv[1:]):
    # print this header (purpose, inputs, outputs, config variables) and exit
    _hdr = [__doc__] if __doc__ else []
    for _l in open(__file__).read().splitlines():
        if not _l.startswith("#"): break
        _hdr.append(_l[2:] if _l.startswith("# ") else _l[1:])
    print("\n".join(_hdr)); print("\nConfig: config/config.sh  |  Docs: Config.qmd, Reference.qmd, guides/"); sys.exit(0)
import os, glob
import scanpy as sc
import scvelo as scv
import anndata as ad
import random, numpy as np
import pandas as pd
SEED = int(os.environ.get("SEED", "20260101")); random.seed(SEED); np.random.seed(SEED)   # config.sh SEED
scv.settings.seed = SEED

WORK   = os.environ["WORK"]
DATA   = os.environ.get("DATA",   f"{WORK}/analysis/data")
OUT    = os.environ.get("OUT",    f"{WORK}/analysis/output")
COUNTS = os.environ.get("COUNTS", f"{WORK}/counts")
MODE   = os.environ.get("VELOCITY_MODE", "stochastic").lower()
N_JOBS = int(os.environ.get("SLURM_CPUS_PER_TASK", "4"))
assert MODE in ("stochastic", "dynamical", "deterministic"), f"bad VELOCITY_MODE {MODE}"
od = f"{OUT}/12_velocity"
os.makedirs(od, exist_ok=True)
scv.settings.figdir = od
scv.settings.verbosity = 2

adata = sc.read_h5ad(f"{DATA}/10_for_velocity.h5ad")
print(f"analyzed object: {adata.shape[0]} cells x {adata.shape[1]} genes")

looms = []
for loom_path in sorted(glob.glob(f"{COUNTS}/*/velocyto/*.loom")):
    sample = loom_path.split("/")[-3]
    ldata = scv.read(loom_path, cache=False)
    # "<sample>:<barcode>x"  ->  "<sample>_<barcode>"
    ldata.obs_names = [
        f"{sample}_{bc.split(':')[-1].rstrip('x')}" for bc in ldata.obs_names
    ]
    ldata.var_names_make_unique()
    looms.append(ldata)
    print(f"loom {sample}: {ldata.shape[0]} cells")
assert looms, f"no velocyto looms found under {COUNTS}/*/velocyto/ - run script 11 (velocyto) first"
ldata = ad.concat(looms) if len(looms) > 1 else looms[0]

adata = scv.utils.merge(adata, ldata)
print(f"after merge with spliced/unspliced: {adata.shape[0]} cells")

scv.pp.filter_and_normalize(adata, min_shared_counts=20, n_top_genes=2000)
scv.pp.moments(adata, n_pcs=30, n_neighbors=30)
if MODE == "dynamical":
    print("==== VELOCITY_MODE=dynamical: recover_dynamics (slow) ====")
    scv.tl.recover_dynamics(adata, n_jobs=N_JOBS)
    scv.tl.velocity(adata, mode="dynamical")
else:
    scv.tl.velocity(adata, mode=MODE)
scv.tl.velocity_graph(adata, n_jobs=N_JOBS)

color = "celltype" if "celltype" in adata.obs else None
if color:
    scv.pl.proportions(adata, groupby=color, save="proportions.png", show=False)
scv.pl.velocity_embedding_stream(adata, basis="umap", color=color,
                                 save="velocity_stream_umap.png", show=False)
scv.pl.velocity_embedding_grid(adata, basis="umap", color=color,
                               save="velocity_grid_umap.png", show=False)
scv.tl.velocity_confidence(adata)
scv.pl.scatter(adata, c=["velocity_length", "velocity_confidence"],
               cmap="coolwarm", save="velocity_confidence.png", show=False)
if MODE == "dynamical":
    scv.tl.latent_time(adata)
    scv.pl.scatter(adata, color="latent_time", color_map="gnuplot",
                   save="latent_time_umap.png", show=False)
    top = adata.var["fit_likelihood"].sort_values(ascending=False).index[:100]
    adata.var.loc[top, ["fit_likelihood", "fit_alpha", "fit_beta", "fit_gamma"]].to_csv(
        f"{od}/top_dynamical_genes.tsv", sep="\t")
# per-cell-type summary of velocity confidence
if color:
    adata.obs.groupby(color)[["velocity_length", "velocity_confidence"]].mean().to_csv(
        f"{od}/velocity_summary_by_celltype.tsv", sep="\t")

# ---- TRAJECTORY_METHOD=cellrank: terminal states and fate probabilities (CellRank 2) --------
# slingshot (10) draws curves through clusters; CellRank combines the velocity graph with
# expression similarity into a Markov chain, finds where cells end up (macrostates that
# are terminal) and gives every cell a probability of reaching each end. Compare the two:
# agreement is reassuring, disagreement says the lineage structure is not simple.
TRAJ = os.environ.get("TRAJECTORY_METHOD", "slingshot").lower()
if TRAJ == "cellrank":
    try:
        import cellrank as cr
        vk = cr.kernels.VelocityKernel(adata).compute_transition_matrix()
        ck = cr.kernels.ConnectivityKernel(adata).compute_transition_matrix()
        kern = 0.8 * vk + 0.2 * ck
        g = cr.estimators.GPCCA(kern)
        n_states = int(os.environ.get("CELLRANK_N_STATES", "0"))
        g.compute_schur(n_components=(n_states + 2) if n_states else 12)
        if n_states:
            g.compute_macrostates(n_states=n_states, cluster_key=color)
        else:
            g.compute_macrostates(cluster_key=color)
        g.predict_terminal_states(method="stability")
        g.compute_fate_probabilities()
        fp = g.fate_probabilities
        pd.DataFrame(np.asarray(fp), index=adata.obs_names, columns=list(fp.names)).round(4).to_csv(
            f"{od}/cellrank_fate_probabilities.tsv", sep="\t")
        adata.obs["cellrank_terminal_state"] = g.terminal_states.astype(str)
        pd.DataFrame({"macrostate": list(g.macrostates.cat.categories),
                      "terminal": [m in list(g.terminal_states.cat.categories) for m in g.macrostates.cat.categories]}).to_csv(
            f"{od}/cellrank_macrostates.tsv", sep="\t", index=False)
        g.plot_macrostates(which="terminal", basis="umap", save=f"{od}/cellrank_terminal_states.png", show=False)
        g.plot_fate_probabilities(basis="umap", same_plot=False, save=f"{od}/cellrank_fate_probabilities.png", show=False)
        drivers = g.compute_lineage_drivers()
        drivers.to_csv(f"{od}/cellrank_lineage_drivers.tsv", sep="\t")
        if color:
            pd.crosstab(adata.obs[color], adata.obs["cellrank_terminal_state"]).to_csv(f"{od}/cellrank_terminal_by_celltype.tsv", sep="\t")
        print(f"==== CellRank: {len(fp.names)} terminal states: {', '.join(fp.names)} ====")
    except Exception as e:   # the velocity results above still stand
        print(f"!!!! CellRank failed ({e}); slingshot (10) remains the trajectory result")

with open(f"{od}/velocity_settings_used.txt", "w") as fh:
    fh.write(f"VELOCITY_MODE={MODE}\nTRAJECTORY_METHOD={TRAJ}\nn_pcs=30\nn_neighbors=30\nn_top_genes=2000\n")
adata.write(f"{od}/adata_velocity.h5ad")
print(f"==== wrote {od}/adata_velocity.h5ad ({MODE} mode) ====")
