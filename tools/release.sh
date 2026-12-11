#!/bin/bash
# =============================================================================
# tools/release.sh - tag a version and publish its GitHub Release (item 13).
#
# In plain words:
#   Every version in CHANGELOG.md gets a git tag (v0.14.0) and a GitHub
#   Release whose notes are that version's CHANGELOG section, so each version
#   is a citable, downloadable snapshot. Run it after the release commit is
#   pushed. With no argument it releases the version in VERSION; give older
#   versions to back-fill their releases (their tags must exist).
#   Needs the GitHub CLI, signed in (`gh auth login`).
#
# Usage, from the repository root:
#   bash tools/release.sh                       # the version in VERSION: tag (if missing), push the tag, release
#   bash tools/release.sh 0.12.0 0.13.0         # back-fill releases for existing tags
# =============================================================================
set -euo pipefail
# never open a pager or an editor: gh pages its output on a terminal, git would ask for a tag message
export GH_PAGER=cat GIT_EDITOR=true GH_PROMPT_DISABLED=1
cd "$(dirname "$0")/.."
command -v gh >/dev/null || { echo "needs the GitHub CLI: https://cli.github.com (brew install gh), then gh auth login"; exit 1; }
[ $# -gt 0 ] || set -- "$(tr -d '[:space:]' < VERSION)"
for v in "$@"; do
  tag="v${v#v}"; ver="${tag#v}"
  notes=$(awk -v v="${ver}" '$0 ~ "^## \\[" v "\\]" {on=1; next} on && /^## \[/ {exit} on {print}' CHANGELOG.md)
  [ -n "${notes}" ] || { echo "!! no CHANGELOG section for ${ver}: skipped"; continue; }
  if ! git rev-parse -q --verify "refs/tags/${tag}" >/dev/null; then
    [ "${ver}" = "$(tr -d '[:space:]' < VERSION)" ] || { echo "!! tag ${tag} missing and ${ver} is not the current VERSION: skipped"; continue; }
    git tag -a "${tag}" -m "${tag}"; echo "tagged ${tag} at $(git rev-parse --short HEAD)"
  fi
  git push origin "${tag}" 2>/dev/null || true
  if gh release view "${tag}" >/dev/null 2>&1; then echo "release ${tag} exists"; continue; fi
  printf '%s\n' "${notes}" | gh release create "${tag}" --title "${tag}" --notes-file - --verify-tag
  echo "released ${tag}"
done
