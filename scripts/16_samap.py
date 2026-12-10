#!/usr/bin/env python
"""16_samap.py - cross-species cell-type mapping with SAMap.

In plain words:
  Matches cell types between two species without needing a one-to-one gene
  table, by aligning the two data sets through all the BLAST similarities
  between their proteins. The answer is a score for every pair of cell types.

Maps cell types between two species' analysed data sets (for example Daphnia
and stickleback, or two Daphnia species) WITHOUT a 1:1 ortholog table: SAMap
uses reciprocal BLAST hits between the two proteomes as an evolving gene-gene
graph and aligns the manifolds (Tarashansky et al. 2021, eLife).

Needs (config.sh): SAMAP_H5AD_A, SAMAP_H5AD_B  (two 10_for_velocity.h5ad files,
                     each with obs['celltype']); SAMAP_ID_A/B two-letter ids;
                   SAMAP_BLAST_DIR  folder with <A>_to_<B>.txt and <B>_to_<A>.txt
                     from tools/samap_blast.sh (tblastx / blastp of the proteomes)
Out: ${OUT}/16_samap/ mapping_table.tsv (cell type x cell type alignment
     scores), samap_umap.pdf, gene_pairs_<ctA>_<ctB>.tsv for the top pairs.
Runs in the separate env envs/environment_samap.yml (SAMap pins old scanpy).
"""
import sys
if any(x in ("--help", "-h") for x in sys.argv[1:]):
    # print this header (purpose, inputs, outputs, config variables) and exit
    _hdr = [l[2:] if l.startswith("# ") else l[1:] for l in open(__file__).read().splitlines() if l.startswith("#")] if __doc__ is None else [__doc__]
    print("\n".join(_hdr)); print("\nConfig: config/config.sh  |  Docs: Config.qmd, Reference.qmd, guides/"); sys.exit(0)
import os, sys
import pandas as pd
import random, numpy as np
SEED = int(os.environ.get("SEED", "20260101")); random.seed(SEED); np.random.seed(SEED)   # config.sh SEED

def ev(k, d=""): return os.environ.get(k, d) or d
OUT = ev("OUT"); od = os.path.join(OUT, "16_samap"); os.makedirs(od, exist_ok=True)
A, B = ev("SAMAP_H5AD_A"), ev("SAMAP_H5AD_B")
idA, idB = ev("SAMAP_ID_A", "aa"), ev("SAMAP_ID_B", "bb")
bdir = ev("SAMAP_BLAST_DIR")
for p in (A, B):
    if not os.path.exists(p): sys.exit(f"missing h5ad: {p}")
if not os.path.isdir(bdir): sys.exit("SAMAP_BLAST_DIR missing - run tools/samap_blast.sh first")
try:
    from samap.mapping import SAMAP
    from samap.analysis import get_mapping_scores, GenePairFinder
    from samalg import SAM
except ImportError:
    sys.exit("samap not installed - build envs/environment_samap.yml")

sams = {}
for sid, path in ((idA, A), (idB, B)):
    sam = SAM(); sam.load_data(path)
    sam.preprocess_data(sum_norm="cell_median", norm="log", thresh_low=0, thresh_high=0.96, min_expression=1)
    sam.run(preprocessing="StandardScaler", npcs=100, weight_PCs=False, k=20, n_genes=3000)
    sams[sid] = sam
sm = SAMAP(sams, f_maps=bdir + "/", keys={idA: "celltype", idB: "celltype"})
sm.run(pairwise=True)
samap = sm.samap
D, MappingTable = get_mapping_scores(sm, {idA: "celltype", idB: "celltype"}, n_top=0)
MappingTable.to_csv(os.path.join(od, "mapping_table.tsv"), sep="\t")
D.to_csv(os.path.join(od, "mapping_top_hits.tsv"), sep="\t")
print(MappingTable.round(2))
try:
    import matplotlib; matplotlib.use("Agg")
    import scanpy as sc
    sc.pl.umap(samap.adata, color="species", show=False)
    import matplotlib.pyplot as plt; plt.savefig(os.path.join(od, "samap_umap.pdf"), bbox_inches="tight")
except Exception as e:
    print("umap plot skipped:", e)
# gene pairs driving the strongest alignments
gpf = GenePairFinder(sm, keys={idA: "celltype", idB: "celltype"})
top = D.stack().sort_values(ascending=False)
n = 0
for (ca, cb), score in top.items():
    if n >= 10 or score < 0.2: break
    try:
        gp = gpf.find_genes(ca, cb)
        pd.DataFrame(gp).to_csv(os.path.join(od, f"gene_pairs_{ca}_{cb}.tsv".replace("/", "_")), sep="\t", index=False)
        n += 1
    except Exception as e:
        print("gene pairs failed for", ca, cb, e)
samap.save_anndata(os.path.join(od, "samap_object.h5ad"))
print("wrote", od)
