#!/bin/bash
# validate/validate_run.sh - check a finished test run against expected/.
# Usage (after submit_all.sh on the test data finished): bash validate/validate_run.sh [rna|atac]
# Checks: every checkpoint and key output exists; cell counts and cluster
# counts fall inside the ranges in expected/ranges.tsv (filled in on the first
# accepted run - see expected/README.md). Exit 1 on any failure.
set -uo pipefail
cd "$(dirname "$0")/.."
export SLURM_SUBMIT_DIR="$PWD/scripts"
source config/config.sh; source validate/config_test.sh
track=${1:-rna}; fail=0
ok()  { echo "  ok    $1"; }
bad() { echo "  FAIL  $1"; fail=1; }
need() { [ -e "$1" ] && ok "$1" || bad "missing $1"; }
range_check() {   # name value
  local line; line=$(awk -v n="$1" -F'\t' '$1==n' validate/expected/ranges.tsv)
  [ -z "$line" ] && { echo "  (no range for $1: value $2)"; return; }
  local lo hi; lo=$(echo "$line" | cut -f2); hi=$(echo "$line" | cut -f3)
  if awk -v v="$2" -v lo="$lo" -v hi="$hi" 'BEGIN{exit !(v>=lo && v<=hi)}'; then ok "$1=$2 in [$lo,$hi]"; else bad "$1=$2 outside [$lo,$hi]"; fi
}
echo "== validating $track run in $WORK (pipeline $(cat VERSION)) =="
if [ "$track" = rna ]; then
  for f in 03_merged_qc.rds 04_merged_dedoub.rds 05_integrated.rds 06_annotated.rds 09_wgcna.rds 10_for_velocity.h5ad; do need "$DATA/$f"; done
  for f in 03_qc/qc_summary.tsv 05_cluster/resolution_sweep.tsv 05_cluster/integration_metrics.tsv \
           06_markers/markers_top20_per_cluster.tsv 06_markers/annotation_log_prefilled.tsv 12_velocity/velocity_summary_by_celltype.tsv; do need "$OUT/$f"; done
  need "$ANALYSIS/provenance/pipeline_version.txt"; need "$ANALYSIS/run_report.html"
  if [ -s "$OUT/03_qc/qc_summary.tsv" ]; then
    col=$(head -1 "$OUT/03_qc/qc_summary.tsv" | tr '\t' '\n' | grep -n '^cells_kept$' | cut -d: -f1)
    cells=$(awk -F'\t' -v c="$col" 'NR>1{s+=$c} END{print s}' "$OUT/03_qc/qc_summary.tsv")
    range_check cells_after_qc "$cells"
  fi
  if [ -s "$OUT/05_cluster/cluster_by_sample_counts.tsv" ]; then
    ncl=$(($(wc -l < "$OUT/05_cluster/cluster_by_sample_counts.tsv") - 1)); range_check n_clusters "$ncl"
  fi
else
  for f in A03_merged_qc.rds A04_dedoub.rds A05_integrated.rds A06_annotated.rds A08_motifs.rds; do need "$ATAC_DATA/$f"; done
  for f in A03_qc/qc_summary.tsv A05_cluster/cluster_by_sample_counts.tsv A08_motifs/motif_settings_used.txt; do need "$ATAC_OUT/$f"; done
  if [ -s "$ATAC_OUT/A05_cluster/cluster_by_sample_counts.tsv" ]; then
    ncl=$(($(wc -l < "$ATAC_OUT/A05_cluster/cluster_by_sample_counts.tsv") - 1)); range_check atac_n_clusters "$ncl"
  fi
fi
[ $fail = 0 ] && echo "== PASS ==" || { echo "== FAIL =="; exit 1; }
