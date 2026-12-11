#!/bin/bash
# =============================================================================
# 00_stage_check.sh — verify the GC3F FASTQ delivery after transfer.
#
# In plain words:
#   Before any computing starts, this script makes sure the sequencing files
#   arrived intact and that the sample sheet and config describe them correctly.
#   A bad transfer or a typo in a sample name found here costs seconds; found
#   inside Cell Ranger it costs a day.
#
# Run on a login node from scripts/:   ./00_stage_check.sh            (scRNA-seq)
#                                       ./00_stage_check.sh atac       (scATAC-seq)
#                                       ./00_stage_check.sh bulk       (bulk RNA-seq)
#                                       ./00_stage_check.sh bulk_atac  (bulk ATAC-seq)
#
# 1. If GC3F shipped checksum files (md5sum.txt / *.md5), verify them —
#    a truncated scp/rsync fails cryptically deep inside cellranger otherwise.
# 2. Either way, write our own manifest (fastq_manifest.md5) for the record.
# 3. Check every fastq_sample prefix in samples.tsv matches real files.
# 4. Check config.sh itself: paths that must exist, the DE design against the
#    sample sheet, and the environment names (the commonest first-run failures).
# 5. Check the lab's delivery record (delivery_record.txt in the FASTQ folder):
#    the lab manager must hold a second copy of the raw data and must have the
#    barcode-to-sample map before anything is computed (handbook learn/gc3f).
# 6. On /scratch, check the files carry the PIRG group, or the purge rule
#    will not find them and quota accounting breaks (handbook skills/talapas).
# =============================================================================
# preflight: builtin STAGE_SKIP_RECORD
set -euo pipefail
cd "$(dirname "$0")"
export SLURM_SUBMIT_DIR="$PWD"
source ../config/config.sh
source ./wf_slurm.sh

# the track argument switches delivery folder, sample sheet and the tools checked
mode="${1:-rna}"
case "${mode}" in
  atac)      FASTQ_DIR="${ATAC_FASTQ_DIR}";  SAMPLES_TSV="${ATAC_SAMPLES_TSV}";  tools="CELLRANGER_ATAC"; envs="ATAC_ENV" ;;
  bulk)      FASTQ_DIR="${BULK_FASTQ_DIR}";  SAMPLES_TSV="${BULK_SAMPLES_TSV}";  tools=""; envs="BULK_ENV R_ENV" ;;
  bulk_atac) FASTQ_DIR="${BATAC_FASTQ_DIR}"; SAMPLES_TSV="${BATAC_SAMPLES_TSV}"; tools=""; envs="BULK_ENV ATAC_ENV" ;;
  rna)       tools="CELLRANGER"; envs="R_ENV PY_ENV"; [ "${COUNTER:-cellranger}" = "starsolo" ] && tools="" ;;
  *) echo "usage: $0 [atac|bulk|bulk_atac]"; exit 1 ;;
esac
echo "== mode: ${mode}: ${FASTQ_DIR}, ${SAMPLES_TSV}"

# ---- 4. config sanity, before anything is submitted ------------------------------
echo "== config: PIRG=${PIRG} WORK=${WORK} SPECIES=${SPECIES} preset='${SPECIES_PRESET:-}'"
cfg_fail=0
for v in GENOME_FASTA GENOME_GTF ${tools}; do
  if [ -e "${!v}" ]; then echo "   OK  ${v}=${!v}"
  elif [ "$v" = GENOME_FASTA ] && [ -d "${CR_REF}" ]; then echo "   --  ${v} absent but CR_REF exists (SKIP_REF=1 run)"
  else echo "   !!  ${v}=${!v} does not exist"; cfg_fail=1; fi
done
[ -e "${FASTQ_DIR}" ]   || { echo "   !!  FASTQ_DIR=${FASTQ_DIR} does not exist"; cfg_fail=1; }
if [ "${mode}" = rna ] && [ "${COUNTER:-cellranger}" = "starsolo" ]; then
  [ -s "${STARSOLO_WHITELIST:-}" ] && echo "   OK  STARSOLO_WHITELIST=${STARSOLO_WHITELIST}" || { echo "   !!  COUNTER=starsolo but STARSOLO_WHITELIST='${STARSOLO_WHITELIST:-}' is not a file (the 10x barcode whitelist; see guides/02b_starsolo)"; cfg_fail=1; }
fi
[ -s "${SAMPLES_TSV}" ] || { echo "   !!  SAMPLES_TSV=${SAMPLES_TSV} missing or empty"; cfg_fail=1; }
for f in ORTHOLOG_TABLE CC_GENES_TSV MITO_GENES_FILE CELLTYPE_MAP MARKER_SETS_TSV EGGNOG_ANNOTATIONS MITO_FASTA MITO_GTF STRESS_GENES_TSV SEX_GENES_TSV GENE_SETS_GMT BATAC_BLACKLIST BULK_DECONV_EXTRA; do
  [ -n "${!f:-}" ] && [ ! -e "${!f}" ] && { echo "   !!  ${f}=${!f} is set but does not exist"; cfg_fail=1; }
done
if [ -s "${SAMPLES_TSV}" ]; then
  hdr=$(head -1 "${SAMPLES_TSV}" | tr -d '\r')
  for col in sample_id fastq_sample ${DE_FACTOR}; do
    echo "${hdr}" | tr '\t' '\n' | grep -qx "${col}" || { echo "   !!  samples.tsv has no '${col}' column (DE_FACTOR=${DE_FACTOR}, DE_DESIGN='${DE_DESIGN}')"; cfg_fail=1; }
  done
  if [ "${MULTIPLEX:-none}" != "none" ]; then
    for col in multiplex_library cmo_id; do
      echo "${hdr}" | tr '\t' '\n' | grep -qx "${col}" || { echo "   !!  MULTIPLEX=${MULTIPLEX} needs a '${col}' column in samples.tsv (see learn/sample_sheet#multiplex)"; cfg_fail=1; }
    done
    [ "${MULTIPLEX}" != "hto" ] || [ -s "${HTO_FEATURE_REF:-}" ] || { echo "   !!  MULTIPLEX=hto needs HTO_FEATURE_REF (feature reference CSV)"; cfg_fail=1; }
  fi
  # every term in DE_DESIGN must be a sample-sheet column
  for term in $(echo "${DE_DESIGN}" | tr '~+*:' '    '); do
    echo "${hdr}" | tr '\t' '\n' | grep -qx "${term}" || { echo "   !!  DE_DESIGN term '${term}' is not a samples.tsv column"; cfg_fail=1; }
  done
  n=$(($(grep -c . "${SAMPLES_TSV}") - 1))
  echo "   design: ${DE_DESIGN} on ${n} sample(s); levels of ${DE_FACTOR}: $(tail -n +2 "${SAMPLES_TSV}" | tr -d '\r' | awk -F'\t' -v c="$(echo "${hdr}" | tr '\t' '\n' | grep -nx "${DE_FACTOR}" | cut -d: -f1)" '{print $c}' | sort | uniq -c | awk '{printf "%s(%s) ", $2, $1}')"
  [ "$n" -lt 2 ] && echo "   note: <2 samples, 07/08 will be skipped"
  # a level of DE_FACTOR that sits entirely in one prep or sequencing batch cannot be told apart from that batch
  fc=$(echo "${hdr}" | tr '\t' '\n' | grep -nx "${DE_FACTOR}" | cut -d: -f1)
  for bcol in prep_batch seq_batch batch; do
    bc=$(echo "${hdr}" | tr '\t' '\n' | grep -nx "${bcol}" | cut -d: -f1); [ -n "${bc}" ] || continue
    conf=$(tail -n +2 "${SAMPLES_TSV}" | tr -d '\r' | awk -F'\t' -v f="${fc}" -v b="${bc}" '{k[$f][$b]=1} END{for(l in k){n=0; for(x in k[l]) n++; if(n==1) printf "%s ", l}}' 2>/dev/null || true)
    nb=$(tail -n +2 "${SAMPLES_TSV}" | tr -d '\r' | cut -f"${bc}" | sort -u | grep -c .)
    [ -n "${conf}" ] && [ "${nb}" -gt 1 ] && echo "   !!  ${bcol}: level(s) ${conf}of ${DE_FACTOR} come from a single ${bcol} - batch and effect are confounded (learn/design#batches)"
  done
fi
if command -v conda >/dev/null 2>&1 || module load "${CONDA_MODULE}" 2>/dev/null; then
  for e in ${envs}; do
    if [ -d "${!e}" ] || conda env list 2>/dev/null | awk '{print $1}' | grep -qx "${!e}"; then echo "   OK  conda env ${!e}"; else echo "   ??  conda env ${!e} (${e}) not found - envs/build_envs.sh $(echo ${e} | cut -d_ -f1 | tr A-Z a-z) before submitting"; fi
  done
fi
[ $cfg_fail -eq 0 ] || { echo "!! config problems above - fix config/config.sh before submitting"; exit 1; }
echo "== config OK"

# ---- 5. lab delivery record: second copy with the lab manager + barcode map ------------
rec="${FASTQ_DIR}/delivery_record.txt"
if [ ! -s "${rec}" ]; then
  echo "!! ${rec} is missing. Copy config/delivery_record_template.txt there and fill it in."
  echo "   Lab rule: raw data is downloaded by you AND by the lab manager (Mark Currey) for duplicate"
  echo "   long-term storage, and he needs the sample metadata, above all the barcode-to-sample map."
  echo "   Set STAGE_SKIP_RECORD=1 to pass without it (own test data only)."
  [ "${STAGE_SKIP_RECORD:-0}" = "1" ] || exit 1
else
  rec_fail=0
  for k in retrieved_by_lab_manager barcode_map; do
    val=$(grep -E "^${k}=" "${rec}" | head -1 | cut -d= -f2- | sed 's/#.*//' | xargs)
    if [ -z "${val}" ]; then echo "   !!  delivery_record.txt: ${k} is empty"; rec_fail=1; else echo "   OK  ${k}=${val}"; fi
  done
  bm=$(grep -E "^barcode_map=" "${rec}" | head -1 | cut -d= -f2- | sed 's/#.*//' | xargs)
  [ -n "${bm}" ] && [ ! -e "${bm}" ] && [ ! -e "${FASTQ_DIR}/${bm}" ] && echo "   ??  barcode_map file '${bm}' not found (path relative to the FASTQ folder or absolute)"
  [ $rec_fail -eq 0 ] || { echo "!! fill retrieved_by_lab_manager and barcode_map in ${rec} (or STAGE_SKIP_RECORD=1 for test data)"; [ "${STAGE_SKIP_RECORD:-0}" = "1" ] || exit 1; }
fi

# ---- 6. scratch group ownership (Talapas purge + quota rule) ------------------------------
case "${FASTQ_DIR}" in /scratch/*|/projects/*)
  want="is.racs.pirg.${PIRG}"
  bad=$(find "${FASTQ_DIR}" -maxdepth 1 -name '*.fastq.gz' ! -group "${want}" 2>/dev/null | wc -l)
  if getent group "${want}" >/dev/null 2>&1 && [ "${bad}" -gt 0 ]; then
    echo "   ??  ${bad} FASTQ file(s) are not in group ${want}; fix with: chgrp -R ${want} ${FASTQ_DIR}  (handbook skills/talapas#storage)"
  fi ;;
esac

cd "${FASTQ_DIR}"
echo "== FASTQ files in ${FASTQ_DIR}: $(ls *.fastq.gz 2>/dev/null | wc -l)"
echo "== matching sample-sheet prefixes to files:"
ok=1
# Read from process substitution, not a pipe: a piped while-loop runs in a
# subshell, so ok=0 set inside it would be lost and a mismatch never failed.
while IFS=$'\t' read -r sid fq rest; do
  n=$(ls "${fq}"_S*_R1_*.fastq.gz 2>/dev/null | wc -l)
  if [ "$n" -gt 0 ]; then echo "   OK  ${sid}: ${n} R1 file(s) for prefix '${fq}'"
  else echo "   !!  ${sid}: NO files match prefix '${fq}'"; ok=0; fi
done < <(tail -n +2 "${SAMPLES_TSV}" | tr -d '\r')
[ "$ok" -eq 1 ] || { echo "!! sample-sheet prefixes without FASTQs - fix the sample sheet or FASTQ directory before running counts"; exit 1; }
if [ -s "${rec}" ] && ! grep -qE "^md5_verified=[^ #]" "${rec}"; then
  sed -i "s/^md5_verified=.*/md5_verified=$(date +%F)/" "${rec}" 2>/dev/null && echo "== recorded md5_verified=$(date +%F) in delivery_record.txt"
fi
# ---- 1-2. checksums: a compute-node job, not the login node (hours of md5 on large deliveries) ----
# submit_*.sh wait for it when it is still queued (wf_slurm.sh stage_dep); STAGE_NO_SUBMIT=1
# skips it (own test data), STAGE_MD5_HERE=1 runs it right here (small deliveries, inside salloc).
if [ "${STAGE_MD5_HERE:-0}" = "1" ]; then
  bash "${SLURM_SUBMIT_DIR}/00_stage_check.sbatch" "${mode}"
elif [ "${STAGE_NO_SUBMIT:-0}" != "1" ] && command -v sbatch >/dev/null 2>&1; then
  mkdir -p "${LOGS}"
  jid=$(cd "${SLURM_SUBMIT_DIR}" && sbatch --parsable ${SB_OPTS} "$(part_for TOOLS)" 00_stage_check.sbatch "${mode}")
  echo "${jid}" > "${LOGS}/stage_check_job_${mode}.txt"
  echo "== checksum job ${jid} submitted (writes ${FASTQ_DIR}/fastq_manifest.md5 and .stage_check_ok); submit_*.sh will wait for it"
else
  echo "== checksums not run here (STAGE_NO_SUBMIT=1 or no sbatch): run 00_stage_check.sbatch on a compute node"
fi
echo "== stage check complete (${mode})"
