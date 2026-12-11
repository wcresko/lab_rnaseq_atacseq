#!/usr/bin/env python3
"""make_test_bulk.py - simulate a tiny salmon run for testing B04 and B05 (no reads, no salmon).

In plain words:
  Writes what salmon (B03) and eggNOG-mapper (13) would leave behind for six
  samples, two conditions, 300 genes of two transcripts each, with 30 genes
  planted as up in "treatment". B04_bulk_de.R and 14_enrichment.R --bulk then
  run on it exactly as on Talapas. The CI "bulk" job in .github/workflows/checks.yml
  uses it; you can too, on a laptop with R:

      python3 tools/make_test_bulk.py /tmp/bulktest

      source /tmp/bulktest/env.sh && cd scripts && Rscript B04_bulk_de.R

Out (under OUTDIR):
  counts_bulk/<sample>/salmon/{quant.sf, aux_info/meta_info.json, lib_format_counts.json}
  ref/salmon/tx2gene.tsv         (no header: transcript, gene)
  ref/eggnog/test.emapper.annotations  (planted genes share GO:0000001)
  samples_bulk.tsv, env.sh       (the variables B04 and B05 read)
"""
import json
import math
import os
import random
import sys

N_GENES, N_PLANTED, FOLD = 300, 30, 4.0
SAMPLES = [(f"{c}_{r}", c, r) for c in ("control", "treatment") for r in (1, 2, 3)]


def nbinom(rng, mu, size=20.0):
    """Negative binomial draw as a gamma-Poisson mixture (dispersion 1/size)."""
    lam = rng.gammavariate(size, mu / size)
    # Poisson by inversion for small lambda, normal approximation for large
    if lam > 500:
        return max(0, int(round(rng.gauss(lam, math.sqrt(lam)))))
    l, k, p = math.exp(-lam), 0, 1.0
    while True:
        p *= rng.random()
        if p <= l:
            return k
        k += 1


def main(out):
    rng = random.Random(42)
    genes = [f"gene{i:04d}" for i in range(1, N_GENES + 1)]
    planted = set(genes[:N_PLANTED])
    base = {g: math.exp(rng.uniform(math.log(20), math.log(2000))) for g in genes}
    tx = [(f"{g}.t{j}", g, rng.randint(800, 4000), 0.7 if j == 1 else 0.3) for g in genes for j in (1, 2)]

    os.makedirs(f"{out}/ref/salmon", exist_ok=True)
    with open(f"{out}/ref/salmon/tx2gene.tsv", "w") as f:
        f.writelines(f"{t}\t{g}\n" for t, g, _, _ in tx)

    for sid, cond, _ in SAMPLES:
        d = f"{out}/counts_bulk/{sid}/salmon"
        os.makedirs(f"{d}/aux_info", exist_ok=True)
        rows = []
        for t, g, length, share in tx:
            mu = base[g] * share * (FOLD if cond == "treatment" and g in planted else 1.0)
            rows.append((t, length, length - 200, nbinom(rng, mu)))
        rpk = [n / el for _, _, el, n in rows]
        scale = 1e6 / sum(rpk)
        with open(f"{d}/quant.sf", "w") as f:
            f.write("Name\tLength\tEffectiveLength\tTPM\tNumReads\n")
            for (t, length, el, n), r in zip(rows, rpk):
                f.write(f"{t}\t{length}\t{el:.3f}\t{r * scale:.4f}\t{n:.3f}\n")
        json.dump({"percent_mapped": round(rng.uniform(82, 92), 2)}, open(f"{d}/aux_info/meta_info.json", "w"))
        json.dump({"expected_format": "ISR", "compatible_fragment_ratio": round(rng.uniform(0.95, 0.99), 4),
                   "strand_mapping_bias": round(rng.uniform(0.01, 0.03), 4)}, open(f"{d}/lib_format_counts.json", "w"))

    os.makedirs(f"{out}/ref/eggnog", exist_ok=True)
    with open(f"{out}/ref/eggnog/test.emapper.annotations", "w") as f:
        f.write("#query\tseed_ortholog\tevalue\tscore\teggNOG_OGs\tmax_annot_lvl\tCOG_category\tDescription\tPreferred_name\tGOs\n")
        for i, g in enumerate(genes):
            terms = ["GO:0000001"] if g in planted else []
            terms.append(f"GO:{1000 + i % 12:07d}")      # twelve background terms of ~25 genes each
            f.write(f"{g}.1\t-\t1e-50\t100\t-\t-\t-\t-\t-\t{','.join(terms)}\n")

    with open(f"{out}/samples_bulk.tsv", "w") as f:
        f.write("sample_id\tfastq_sample\tcondition\treplicate\n")
        f.writelines(f"{s}\t{s}\t{c}\t{r}\n" for s, c, r in SAMPLES)

    with open(f"{out}/env.sh", "w") as f:
        f.write(f"""# variables for B04_bulk_de.R and 14_enrichment.R --bulk on the simulated run
export WORK={out} OUT={out}/analysis/output DATA={out}/analysis/data
export COUNTS_BULK={out}/counts_bulk BULK_SAMPLES_TSV={out}/samples_bulk.tsv
export BULK_DATA={out}/analysis/bulk/data BULK_OUT={out}/analysis/bulk/output
export BULK_QUANT=salmon BULK_LIBTYPE=A SALMON_INDEX={out}/ref/salmon
export DE_FACTOR=condition DE_DESIGN="~ condition" DE_METHOD=${{DE_METHOD:-deseq2}}
export EGGNOG_ANNOTATIONS={out}/ref/eggnog/test.emapper.annotations GO_SOURCE=eggnog GSEA=1 KEGG=0
export WF_NO_SEURAT=1 SEED=1
""")
    print(f"simulated {len(SAMPLES)} samples, {N_GENES} genes ({N_PLANTED} planted up {FOLD:g}x in treatment) under {out}")


if __name__ == "__main__":
    if len(sys.argv) != 2 or sys.argv[1] in ("-h", "--help"):
        sys.exit(__doc__)
    main(os.path.abspath(sys.argv[1]))
