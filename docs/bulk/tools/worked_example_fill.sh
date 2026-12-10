#!/bin/bash
# tools/worked_example_fill.sh - pull the numbers and figures for learn/worked_example.qmd
# out of a finished run.
#
# In plain words:
#   The worked example page is written around one real run. This script reads
#   that run's tables, prints the numbers the page's "tbd" markers stand for,
#   and copies the figures it shows into images/worked_example/ so the page
#   can include them. Paste the printed block into the page (or hand it to
#   whoever edits it) and commit the images.
#
# Usage, from the repository root:  bash tools/worked_example_fill.sh [WORK]
#   WORK defaults to the value in config/config.sh.
set -uo pipefail
cd "$(dirname "$0")/.." || exit 1
export SLURM_SUBMIT_DIR="$PWD/scripts"
source config/config.sh >/dev/null 2>&1
WORK=${1:-$WORK}; OUT=${WORK}/analysis/output; DATA=${WORK}/analysis/data; COUNTS=${WORK}/counts
img=images/worked_example; mkdir -p "$img"
col() { head -1 "$1" | tr '\t' '\n' | grep -n "^$2\$" | cut -d: -f1; }   # column index by name
sum_col() { local c; c=$(col "$1" "$2"); [ -n "$c" ] && awk -F'\t' -v c="$c" 'NR>1{s+=$c} END{print s}' "$1"; }
med_col() { local c; c=$(col "$1" "$2"); [ -n "$c" ] && awk -F'\t' -v c="$c" 'NR>1{print $c}' "$1" | sort -n | awk '{a[NR]=$1} END{print a[int((NR+1)/2)]}'; }
echo "## Numbers for learn/worked_example.qmd (run: $WORK, pipeline $(cat "$WORK/analysis/provenance/pipeline_version.txt" 2>/dev/null || cat VERSION))"
echo
echo "Cell Ranger per sample (outs/metrics_summary.csv):"
for d in "$COUNTS"/*/outs; do
  s=$(basename "$(dirname "$d")"); m="$d/metrics_summary.csv"; [ -s "$m" ] || continue
  python3 - "$s" "$m" <<'PY'
import csv,sys
s,m=sys.argv[1],sys.argv[2]; r=next(csv.DictReader(open(m)))
keys=["Estimated Number of Cells","Mean Reads per Cell","Median Genes per Cell","Sequencing Saturation","Reads Mapped Confidently to Transcriptome"]
print("  "+s+": "+"; ".join(f"{k}={r.get(k,'?')}" for k in keys))
PY
done
q="$OUT/03_qc/qc_summary.tsv"
if [ -s "$q" ]; then
  echo "03 QC: cells_before=$(sum_col "$q" cells_before 2>/dev/null) cells_kept=$(sum_col "$q" cells_kept) median_genes=$(med_col "$q" median_genes 2>/dev/null) median_mt=$(med_col "$q" median_percent_mt 2>/dev/null)"
fi
d="$OUT/04_doublets/doublet_summary.tsv"; [ -s "$d" ] && echo "04 doublets: $(awk -F'\t' 'NR>1{printf "%s=%s%% ", $1, $NF}' "$d")"
im="$OUT/05_cluster/integration_metrics.tsv"; [ -s "$im" ] && echo "05 integration metrics: $(tail -n +2 "$im" | tr '\t' '=' | tr '\n' ' ')"
rs="$OUT/05_cluster/resolution_sweep.tsv"; [ -s "$rs" ] && echo "05 resolution sweep:" && sed 's/^/  /' "$rs"
cb="$OUT/05_cluster/cluster_by_sample_counts.tsv"; [ -s "$cb" ] && echo "05 clusters: $(($(wc -l < "$cb") - 1))"
ds="$OUT/07_de/de_summary.tsv"; [ -s "$ds" ] && echo "07 DE summary:" && sed 's/^/  /' "$ds"
gm="$OUT/09_wgcna/gene_modules.tsv"; [ -s "$gm" ] && echo "09 modules: $(cut -f2 "$gm" | tail -n +2 | sort -u | wc -l)"
vs="$OUT/12_velocity/velocity_summary_by_celltype.tsv"; [ -s "$vs" ] && echo "12 velocity summary rows: $(($(wc -l < "$vs") - 1))"
echo
echo "Wall times (sacct, last 7 days, this user):"
sacct -u "$USER" -S "$(date -d '7 days ago' +%F 2>/dev/null || date -v-7d +%F)" --format=JobName%20,Elapsed,MaxRSS,State -n 2>/dev/null | grep -E 'mkref|count|R_steps|velocyto|scvelo|report|atac|bulk' | sort -u | sed 's/^/  /'
echo
echo "## Figures copied to $img/"
n=0
for f in 03_qc/knee_*.png 03_qc/qc_violin.png 05_cluster/umap_clusters.png 05_cluster/umap_before_after_integration.png 05_cluster/resolution_sweep_clustree.png 06_markers/markers_dotplot.png 07_de/pca_pseudobulk.png 08_da/da_beeswarm.png 09_wgcna/module_trait.png 10_trajectory/umap_slingshot.png 12_velocity/velocity_stream.png 14_enrichment/ora_*.png; do
  for p in "$OUT"/$f; do [ -s "$p" ] || continue; cp "$p" "$img/$(basename "$p")"; n=$((n+1)); echo "  $(basename "$p")"; done
done
echo "$n figures. Add them to learn/worked_example.qmd as ![caption](../images/worked_example/<name>.png)."
