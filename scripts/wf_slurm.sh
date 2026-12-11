#!/bin/bash
# wf_slurm.sh - sourced by the submit scripts: per-step partition choice.
#
# In plain words:
#   Every job goes to SLURM_PARTITION (config.sh) unless a PART_<step> override
#   is set, e.g. PART_01=computelong for a huge genome. Talapas2 limits:
#   compute 1 day, computelong 14 days, memory up to 4 TB, gpu/gpulong A100,
#   interactive 12 h (handbook skills/talapas). Printing the choice keeps the log honest.
# stage_dep <mode>: "afterok:<jobid>" while the checksum job of 00_stage_check.sh is still in
# the queue (and no .stage_check_ok marker is newer than it), else "". The submit scripts put it on
# their first job so a run never starts on a delivery whose checksums failed.
stage_dep() {
  local f="${LOGS}/stage_check_job_${1:-rna}.txt" jid
  [ -s "${f}" ] || return 0
  jid=$(cat "${f}")
  if squeue -h -j "${jid}" 2>/dev/null | grep -q .; then echo "afterok:${jid}"; fi
}
# join dependency specs: dep_join "afterok:1" "" "afterok:2" -> "--dependency=afterok:1:2"
dep_join() {
  local ids="" d
  for d in "$@"; do [ -n "${d}" ] || continue; ids="${ids}${ids:+:}${d#afterok:}"; done
  [ -z "${ids}" ] || echo "--dependency=afterok:${ids}"
}
part_for() {
  local v="PART_$1" p
  p="${!v:-}"; [ -n "${p}" ] || p="${SLURM_PARTITION:-compute}"
  echo "--partition=${p}"
}
