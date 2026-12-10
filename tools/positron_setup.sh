#!/bin/bash
# =============================================================================
# tools/positron_setup.sh - the two ~/.ssh/config entries Positron needs for Talapas.
#
# In plain words:
#   Prints (or appends to ~/.ssh/config) a `talapas` host for editing and
#   submitting on a login node, and a `talapas-node` host that reaches the
#   compute node your salloc job is running on, so Positron's R and Python
#   sessions run on compute. Run it on YOUR computer, not on Talapas.
#
# Usage:
#   bash tools/positron_setup.sh <duckid>            # print the entries
#   bash tools/positron_setup.sh <duckid> --write    # append them to ~/.ssh/config if absent
#
# Afterwards, in Positron: Remote-SSH: Connect to Host -> talapas (editing) or
# talapas-node (after `salloc ...` in a talapas terminal). See
# the computing handbook, Positron and Jupyter (skills/positron_jupyter.html#connect).
# =============================================================================
set -euo pipefail
duckid="${1:-}"
[ -n "${duckid}" ] || { echo "usage: bash tools/positron_setup.sh <duckid> [--write]" >&2; exit 1; }
write=0; [ "${2:-}" = "--write" ] && write=1
cfg="${HOME}/.ssh/config"

block=$(cat <<EOF

# --- Talapas (written by tools/positron_setup.sh) ---
Host talapas
    HostName login.talapas.uoregon.edu
    User ${duckid}
    IdentityFile ~/.ssh/id_ed25519
    ServerAliveInterval 120
    ControlMaster auto
    ControlPath ~/.ssh/cm-%r@%h:%p
    ControlPersist 4h

# A compute node you hold with:  salloc --account=nereus --partition=interactive --cpus-per-task=4 --mem=32G --time=4:00:00
# The ProxyCommand asks the login node which node your newest running job is on and tunnels there.
Host talapas-node
    User ${duckid}
    ProxyCommand ssh talapas 'node=\$(squeue -u \$USER -h -t R -o "%N" | head -n1); [ -n "\$node" ] || { echo "no running job: run salloc first" >&2; exit 1; }; nc \$node 22'
    StrictHostKeyChecking no
    UserKnownHostsFile /dev/null
    ServerAliveInterval 120
EOF
)

if [ "${write}" -eq 1 ]; then
  mkdir -p "${HOME}/.ssh"; chmod 700 "${HOME}/.ssh"
  touch "${cfg}"; chmod 600 "${cfg}"
  if grep -q '^Host talapas-node' "${cfg}"; then
    echo "${HOME}/.ssh/config already has Host talapas-node; nothing written. Edit it by hand if needed." >&2
    exit 0
  fi
  printf '%s\n' "${block}" >> "${cfg}"
  echo "appended Host talapas and Host talapas-node to ${cfg}"
  echo "next: ssh-copy-id ${duckid}@login.talapas.uoregon.edu   (once), then in Positron: Remote-SSH: Connect to Host -> talapas"
else
  printf '%s\n' "${block}"
  echo
  echo "# To append this to ~/.ssh/config:  bash tools/positron_setup.sh ${duckid} --write" >&2
fi
