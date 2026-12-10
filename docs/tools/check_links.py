#!/usr/bin/env python3
"""tools/check_links.py - every internal link and anchor of the rendered site resolves.

In plain words: after `quarto render`, walk every HTML page, collect href/src
that point inside the site, and check the target file (and #anchor id) exists.
Exit 1 with a list of broken links otherwise. Used by preflight-minded humans
and by .github/workflows/checks.yml.
Usage: python3 tools/check_links.py [docs]
"""
import os, re, sys, html
root = sys.argv[1] if len(sys.argv) > 1 else "docs"
pages = {}
for d, _, fs in os.walk(root):
    for f in fs:
        if f.endswith(".html"):
            p = os.path.join(d, f); t = open(p, encoding="utf-8", errors="replace").read()
            t = re.sub(r"<script\b.*?</script>", "", t, flags=re.S)   # template strings inside scripts are not links
            pages[p] = (t, set(re.findall(r'\sid="([^"]+)"', t)) | set(re.findall(r"\sname=\"([^\"]+)\"", t)))
broken = []; checked = 0
for p, (t, _) in pages.items():
    base = os.path.dirname(p)
    for m in re.finditer(r'(?:href|src)="([^"]+)"', t):
        u = html.unescape(m.group(1))
        if re.match(r"^(https?:|mailto:|javascript:|data:|#$|//)", u) or u.startswith("#!"): continue
        if not re.search(r"\.(html?|png|jpe?g|svg|gif|pdf|csv|tsv|txt|md|yml|yaml|sh|sbatch|R|py|bib|def|cff|scss|css|js|gmt|tar|gz|rds)$", u.split("#")[0]) and "." not in os.path.basename(u.split("#")[0]) and not u.startswith("#"):
            if os.path.exists(os.path.normpath(os.path.join(base, u.split("#")[0]))): checked += 1; continue   # a resource file without an extension (LICENSE)
        checked += 1
        path, _, anchor = u.partition("#")
        target = p if path == "" else os.path.normpath(os.path.join(base, path.split("?")[0]))
        if path and not os.path.exists(target):
            if os.path.isdir(target) and os.path.exists(os.path.join(target, "index.html")): target = os.path.join(target, "index.html")
            else: broken.append(f"{p}: {u} (missing file)"); continue
        if anchor and target in pages and anchor not in pages[target][1] and not anchor.startswith(("fn", "fnref", "cb", "tbl", "fig", "quarto")):
            broken.append(f"{p}: {u} (missing anchor)")
print(f"checked {checked} links in {len(pages)} pages; {len(broken)} broken")
for b in broken: print("  " + b)
sys.exit(1 if broken else 0)
