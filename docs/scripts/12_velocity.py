# 12_velocity.py — scVelo RNA velocity. (Module 15, Python half.)
# In:  ${DATA}/10_for_velocity.h5ad  +  ${COUNTS}/<sample>/velocyto/*.loom
# Out: ${OUT}/12_velocity/ figures + adata_velocity.h5ad
#
# Cell-name convention: 03 renamed cells "<sample>_<barcode>"; loom cells
# arrive as "<sample>:<barcode>x" and are converted to the same form here, so
# scv.utils.merge can align them.

import os, glob
import scanpy as sc
import scvelo as scv
import anndata as ad

WORK   = os.environ["WORK"]
DATA   = os.environ.get("DATA",   f"{WORK}/analysis/data")
OUT    = os.environ.get("OUT",    f"{WORK}/analysis/output")
COUNTS = os.environ.get("COUNTS", f"{WORK}/counts")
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
scv.tl.velocity(adata, mode="stochastic")
scv.tl.velocity_graph(adata)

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

adata.write(f"{od}/adata_velocity.h5ad")
print(f"==== wrote {od}/adata_velocity.h5ad ====")
