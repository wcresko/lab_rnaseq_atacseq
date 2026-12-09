#!/bin/bash
#SBATCH --account=nereus
# (fallback account; submit scripts pass --account=${PIRG} from config.sh, which overrides it)
#SBATCH --partition=compute
#SBATCH --job-name=starsolo_count
#SBATCH --output=../logs/%x_%A_%a.out
#SBATCH --error=../logs/%x_%A_%a.err
#SBATCH --time=12:00:00
#SBATCH --nodes=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=64G
#SBATCH --array=1-4
# -----------------------------------------------------------------------------
# Step 02b - STARsolo counting, one array task per sample (COUNTER=starsolo).
# Writes the Cell Ranger layout that 03 and the report expect:
#   ${COUNTS}/<sample_id>/outs/{filtered,raw}_feature_bc_matrix/{matrix.mtx.gz,
#   features.tsv.gz,barcodes.tsv.gz}, outs/metrics_summary.csv, outs/possorted_genome_bam.bam
#
# In plain words:
#   Does what Cell Ranger count does, with STAR: assigns each read to a cell
#   barcode and a gene, calls cells with the EmptyDrops-style filter Cell Ranger
#   uses, and writes the same files in the same places. Introns are counted
#   (GeneFull) when CR_INCLUDE_INTRONS=true, matching 02.
#
# Needs: the 10x barcode whitelist for the chemistry (STARSOLO_WHITELIST in
#   config.sh; the files ship inside Cell Ranger under lib/python/cellranger/
#   barcodes/, e.g. 3M-february-2018.txt.gz for 3' v3/v3.1, 3M-3pgex-may-2023
#   for v4, 737K-august-2016.txt for v2 / 5' libraries).
# Checkpoint: skipped when outs/metrics_summary.csv exists.
# -----------------------------------------------------------------------------
set -euo pipefail
source "${SLURM_SUBMIT_DIR}/../config/config.sh"
module purge; module load "${CONDA_MODULE}"
eval "$(conda shell.bash hook)" 2>/dev/null || true
conda activate "${BULK_ENV}"
T="${SLURM_CPUS_PER_TASK}"
line=$(sed -n "$((SLURM_ARRAY_TASK_ID + 1))p" "${SAMPLES_TSV}" | tr -d '\r')
sample_id=$(echo "${line}" | cut -f1); fastq_sample=$(echo "${line}" | cut -f2)
[ -n "${sample_id}" ] || { echo "No row ${SLURM_ARRAY_TASK_ID} in ${SAMPLES_TSV}"; exit 1; }
out="${COUNTS}/${sample_id}"; mkdir -p "${out}/outs"
if [ -s "${out}/outs/metrics_summary.csv" ]; then echo "==== SKIP ${sample_id} (checkpoint exists) ===="; exit 0; fi
wl="${STARSOLO_WHITELIST:-}"; [ -s "${wl}" ] || { echo "!! STARSOLO_WHITELIST=${wl} not found (see header)"; exit 1; }
case "${wl}" in *.gz) wl_use="${out}/whitelist.txt"; zcat "${wl}" > "${wl_use}" ;; *) wl_use="${wl}" ;; esac
r1=$(ls "${FASTQ_DIR}/${fastq_sample}"_S*_R1_*.fastq.gz | sort | tr '\n' ',' | sed 's/,$//')
r2=$(ls "${FASTQ_DIR}/${fastq_sample}"_S*_R2_*.fastq.gz | sort | tr '\n' ',' | sed 's/,$//')
[ -n "${r1}" ] && [ -n "${r2}" ] || { echo "!! no R1/R2 for prefix ${fastq_sample} in ${FASTQ_DIR}"; exit 1; }
# UMI length: 12 for 3' v3/v3.1/v4 and 5' v2+, 10 for 3' v2
umi="${STARSOLO_UMI_LEN:-12}"
feat="Gene"; [ "${CR_INCLUDE_INTRONS:-true}" = "true" ] && feat="GeneFull"
echo "==== STARsolo ${sample_id}: features=${feat}, UMI ${umi} bp, whitelist $(basename "${wl}") ===="
cd "${out}"
STAR --runThreadN "${T}" --genomeDir "${STAR_INDEX}" --readFilesCommand zcat \
     --readFilesIn "${r2}" "${r1}" \
     --soloType CB_UMI_Simple --soloCBwhitelist "${wl_use}" --soloUMIlen "${umi}" \
     --soloFeatures "${feat}" --soloMultiMappers EM \
     --soloCellFilter EmptyDrops_CR "${EXPECT_CELLS}" 0.99 10 45000 90000 500 0.01 20000 0.01 10000 \
     --soloUMIfiltering MultiGeneUMI_CR --soloUMIdedup 1MM_CR --soloCBmatchWLtype 1MM_multi_Nbase_pseudocounts \
     --clipAdapterType CellRanger4 --outFilterScoreMin 30 \
     --outSAMtype BAM SortedByCoordinate --outSAMattributes NH HI nM AS CR UR CB UB GX GN sS sQ sM \
     --limitBAMsortRAM 50000000000 --outFileNamePrefix "${out}/"
# Cell Ranger layout
for m in filtered raw; do
  d="${out}/outs/${m}_feature_bc_matrix"; mkdir -p "${d}"
  for f in matrix.mtx features.tsv barcodes.tsv; do gzip -c "${out}/Solo.out/${feat}/${m}/${f}" > "${d}/${f}.gz"; done
done
mv "${out}/Aligned.sortedByCoord.out.bam" "${out}/outs/possorted_genome_bam.bam"; samtools index "${out}/outs/possorted_genome_bam.bam"
# metrics_summary.csv in Cell Ranger's column style, from Solo.out/<feat>/Summary.csv
python3 - "${out}/Solo.out/${feat}/Summary.csv" "${out}/outs/metrics_summary.csv" <<'PY'
import csv, sys
s = dict(csv.reader(open(sys.argv[1])))
def pct(k): return f"{float(s.get(k, 0))*100:.1f}%"
rows = [("Estimated Number of Cells", s.get("Estimated Number of Cells", "")),
        ("Mean Reads per Cell", s.get("Mean Reads per Cell", "")),
        ("Median Genes per Cell", s.get("Median GeneFull per Cell", s.get("Median Gene per Cell", ""))),
        ("Number of Reads", s.get("Number of Reads", "")),
        ("Valid Barcodes", pct("Reads With Valid Barcodes")),
        ("Sequencing Saturation", pct("Sequencing Saturation")),
        ("Reads Mapped Confidently to Genome", pct("Reads Mapped to Genome: Unique")),
        ("Reads Mapped Confidently to Transcriptome", pct("Reads Mapped to GeneFull: Unique GeneFull") if "Reads Mapped to GeneFull: Unique GeneFull" in s else pct("Reads Mapped to Gene: Unique Gene")),
        ("Fraction Reads in Cells", pct("Fraction of Unique Reads in Cells")),
        ("Median UMI Counts per Cell", s.get("Median UMI per Cell", "")),
        ("Total Genes Detected", s.get("Total GeneFull Detected", s.get("Total Gene Detected", "")))]
w = csv.writer(open(sys.argv[2], "w")); w.writerow([r[0] for r in rows]); w.writerow([r[1] for r in rows])
PY
cat > "${out}/outs/cellranger_flags_used.txt" <<EOF2
counter=starsolo
STAR=$(STAR --version)
features=${feat}
umi_len=${umi}
whitelist=${wl}
expect_cells=${EXPECT_CELLS}
reference=${STAR_INDEX}
EOF2
rm -f "${out}/whitelist.txt"
echo "==== done: ${out}/outs/ ($(head -2 "${out}/outs/metrics_summary.csv" | tail -1 | cut -d, -f1) cells) ===="
