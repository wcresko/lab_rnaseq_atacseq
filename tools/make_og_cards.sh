#!/bin/bash
# =============================================================================
# tools/make_og_cards.sh - the social preview images (images/og_{sc,bulk,root}.png).
#
# In plain words:
#   When a site link is pasted into Slack, email or a slide tool, it shows the
#   page's Open Graph image. This draws one 1200x630 card per site (the site's
#   hero image under its title) and saves it as PNG with headless Chrome. The
#   PNGs are committed; rerun only when a title or hero image changes.
#
# Usage, from the repository root:  bash tools/make_og_cards.sh
# Needs google-chrome (or chromium) on PATH.
# =============================================================================
set -euo pipefail
cd "$(dirname "$0")/.."
chrome=$(command -v google-chrome || command -v chromium || command -v chromium-browser || true)
[ -n "${chrome}" ] || { echo "needs google-chrome or chromium on PATH"; exit 1; }
tmp=$(mktemp -d)
card() {   # card <out> <hero svg> <title> <subtitle>
  cat > "${tmp}/card.html" <<HTML
<html><head><style>
body{margin:0;width:1200px;height:630px;background:linear-gradient(135deg,#fbfdfd,#e6f2ef);font-family:Helvetica,Arial,sans-serif;overflow:hidden}
.bar{height:12px;background:linear-gradient(90deg,#1b6e63,#2a9d8f,#8ab17d,#e9c46a,#f4a261,#e76f51,#c77dff,#5e60ce,#4ea8de)}
h1{margin:34px 56px 4px 56px;font-size:58px;color:#17605a}
p{margin:0 56px 22px 56px;font-size:28px;color:#40514e}
img.hero{display:block;margin:0 56px;width:1088px;height:395px;object-fit:cover;border-radius:16px}
img.mark{position:absolute;right:56px;top:40px;width:72px}
</style></head><body><div class="bar"></div>
<img class="mark" src="$(pwd)/images/mark.svg"><h1>$3</h1><p>$4</p>
<img class="hero" src="$(pwd)/$2"></body></html>
HTML
  "${chrome}" --headless=new --no-sandbox --disable-gpu --hide-scrollbars --window-size=1200,630 \
    --screenshot="$(pwd)/$1" "file://${tmp}/card.html" >/dev/null 2>&1
  echo "wrote $1"
}
card images/og_sc.png   images/hero_cells.svg "Cresko Lab single-cell analysis" "scRNA-seq and scATAC-seq on Talapas, for non-model species"
card images/og_bulk.png images/hero_bulk.svg  "Cresko Lab bulk analysis"        "Bulk RNA-seq and bulk ATAC-seq on Talapas, for non-model species"
card images/og_root.png images/hero_cells.svg "Cresko Lab analysis"             "Single-cell, bulk, and the computing handbook"
rm -rf "${tmp}"
