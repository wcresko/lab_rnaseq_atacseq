#!/bin/bash
# wf_slurm.sh - sourced by the submit scripts: per-step partition choice.
#
# In plain words:
#   Every job goes to SLURM_PARTITION (config.sh) unless a PART_<step> override
#   is set, e.g. PART_01=computelong for a huge genome. Talapas2 limits:
#   compute 1 day, computelong 14 days, memory up to 4 TB, gpu/gpulong A100,
#   interactive 12 h (learn/talapas). Printing the choice keeps the log honest.
part_for() {
  local v="PART_$1" p
  p="${!v:-}"; [ -n "${p}" ] || p="${SLURM_PARTITION:-compute}"
  echo "--partition=${p}"
}
