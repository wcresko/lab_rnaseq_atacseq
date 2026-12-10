#!/usr/bin/env python3
"""tools/anchors.py - list every page and anchor of the rendered site.

In plain words: after `quarto render`, write docs/anchors.txt with one line
per page ("skills/slurm.html") and one per anchor ("skills/slurm.html#debug"),
so that the analysis sites' link checker can verify their links to this
site without crawling it. Run by preflight and by the GitHub Actions check.
Usage: python3 tools/anchors.py [docs]
"""
import os, re, sys
root = sys.argv[1] if len(sys.argv) > 1 else "docs"
lines = []
for d, _, fs in os.walk(root):
    for f in sorted(fs):
        if not f.endswith(".html"): continue
        p = os.path.join(d, f); rel = os.path.relpath(p, root).replace(os.sep, "/")
        if rel.startswith("site_libs/"): continue
        t = open(p, encoding="utf-8", errors="replace").read()
        t = re.sub(r"<script\b.*?</script>", "", t, flags=re.S)
        lines.append(rel)
        for a in sorted(set(re.findall(r'\sid="([^"]+)"', t))):
            if a.startswith(("quarto-", "fn", "fnref", "cb", "title-block", "toc-", "navbar", "TOC", "listing", "callout-", "ref-", "refs")): continue
            lines.append(f"{rel}#{a}")
out = os.path.join(root, "anchors.txt")
open(out, "w", encoding="utf-8").write("\n".join(lines) + "\n")
print(f"wrote {out}: {sum(1 for l in lines if '#' not in l)} pages, {sum(1 for l in lines if '#' in l)} anchors")
