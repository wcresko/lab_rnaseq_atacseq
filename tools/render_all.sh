#!/bin/bash
# =============================================================================
# tools/render_all.sh - render the three sites into docs/ (what GitHub Pages serves).
#
# In plain words:
#   docs/ holds the root landing page (index.html), the single-cell site (sc/),
#   the bulk site (bulk/) and a redirect page at every URL of the old one-site
#   layout (until v1.0). docs/ is not committed: .github/workflows/publish.yml
#   runs this script on every push to main and deploys docs/ to GitHub Pages;
#   run it locally to preview (open docs/index.html, or
#   `python3 -m http.server -d docs` and http://localhost:8000/). This script regenerates the generated includes, renders the three
#   Quarto profiles, writes the redirects and checks every internal link, in
#   that order. Run it instead of `quarto render`.
#
# Usage, from the repository root:
#   bash tools/render_all.sh            # everything
#   bash tools/render_all.sh sc         # one profile only (sc | bulk | root), no redirects or link check
# =============================================================================
set -euo pipefail
cd "$(dirname "$0")/.."
only="${1:-}"
q() { quarto "$@"; }

if [ -z "${only}" ]; then
  echo "== generated includes"
  python3 tools/config_doc.py
  python3 tools/crosswalk.py
  python3 tools/glossary_build.py --site sc
  python3 tools/glossary_build.py --site bulk
  python3 tools/format_code_blocks.py
  python3 tools/git_mtimes.py          # "Modified" dates from git, not from the checkout time
  echo "== clearing docs/"
  mkdir -p docs
  find docs -mindepth 1 -maxdepth 1 ! -name .nojekyll -exec rm -rf {} +
fi

render() {
  echo "== render --profile $1"
  case "$1" in sc|bulk) python3 tools/select_profile.py "$1" ;; esac
  q render --profile "$1" 2>&1 | tee "logs/render_$1.log" | grep -vE '^\s*$' | grep -iE 'WARN|ERROR|Output created' || true
  if grep -qiE 'WARN|ERROR' "logs/render_$1.log"; then echo "!! warnings in logs/render_$1.log"; fi
}
mkdir -p logs docs
case "${only}" in
  root|"") render root
           cp docs/_root/index_root.html docs/index.html
           rm -rf docs/_root ;;
esac
[ "${only}" = "" ] || [ "${only}" = "sc" ]   && render sc
[ "${only}" = "" ] || [ "${only}" = "bulk" ] && render bulk
touch docs/.nojekyll

if [ -z "${only}" ]; then
  echo "== redirects for the old one-site URLs"
  python3 tools/redirects.py
  python3 tools/anchors.py docs/sc && python3 tools/anchors.py docs/bulk
  echo "== link check (links to the computing handbook are checked against its anchors.txt; set CORE_ANCHORS=/path to use a local copy)"
  python3 tools/check_links.py docs ${CORE_ANCHORS:+--anchors=https://wcresko.github.io/lab_computing=${CORE_ANCHORS}}
fi
echo "done: docs/index.html, docs/sc/, docs/bulk/"
