#!/usr/bin/env python3
"""tools/check_links.py - every internal link and anchor of the rendered site resolves.

In plain words: after a render, walk every HTML page, collect href/src that
point inside the site, and check the target file (and #anchor id) exists.
Links to the lab's other sites (the URLs in _variables.yml: core, sc, bulk)
are checked too: against a local render when one is present under the given
root (docs/sc, docs/bulk), otherwise against the anchors.txt that each site
publishes (tools/anchors.py), fetched from the live site or given with
--anchors URL=FILE. Exit 1 with a list of broken links otherwise. Used by
preflight, tools/render_all.sh and .github/workflows/checks.yml.
Usage: python3 tools/check_links.py [docs] [--anchors https://…/lab_computing=/path/anchors.txt] [--offline]
"""
import os, re, sys, html, urllib.request
args = [a for a in sys.argv[1:] if not a.startswith("--")]
root = args[0] if args else "docs"
offline = "--offline" in sys.argv
given = dict(a.split("=", 1) for a in (x[len("--anchors="):] for x in sys.argv[1:] if x.startswith("--anchors=")))

# the lab's sites, from _variables.yml (core, sc, bulk): URL -> local dir under root, if rendered here
sites = {}
here = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
vy = os.path.join(here, "_variables.yml")
if os.path.exists(vy):
    for m in re.finditer(r'^(core|sc|bulk):\s*"([^"]+)"', open(vy, encoding="utf-8").read(), re.M):
        url = m.group(2).rstrip("/")
        local = os.path.join(root, m.group(1)) if os.path.isdir(os.path.join(root, m.group(1))) else None
        sites[url] = local

pages = {}
for d, _, fs in os.walk(root):
    for f in fs:
        if f.endswith(".html"):
            p = os.path.join(d, f); t = open(p, encoding="utf-8", errors="replace").read()
            t = re.sub(r"<script\b.*?</script>", "", t, flags=re.S)   # template strings inside scripts are not links
            pages[p] = (t, set(re.findall(r'\sid="([^"]+)"', t)) | set(re.findall(r"\sname=\"([^\"]+)\"", t)))

remote = {}   # site url -> set of "path" and "path#anchor" from its anchors.txt, or None if unavailable
def remote_anchors(url):
    if url in remote: return remote[url]
    src = given.get(url)
    text = None
    try:
        if src: text = open(src, encoding="utf-8").read()
        elif not offline:
            with urllib.request.urlopen(url + "/anchors.txt", timeout=15) as r: text = r.read().decode("utf-8")
    except Exception as e:
        print(f"  note: no anchors.txt for {url} ({e}); its links are skipped, not failed")
    remote[url] = set(text.split()) if text else None
    return remote[url]

broken = []; checked = 0; skipped = 0
for p, (t, _) in pages.items():
    base = os.path.dirname(p)
    for m in re.finditer(r'(?:href|src)="([^"]+)"', t):
        u = html.unescape(m.group(1))
        site = next((s for s in sites if u == s or u.startswith(s + "/")), None)
        if site:
            rest = u[len(site):].lstrip("/")
            path, _, anchor = rest.partition("#")
            if path == "" or path.endswith("/"): path += "index.html"
            if sites[site]:                                  # rendered locally: check the file
                u = os.path.relpath(os.path.join(sites[site], path), base).replace(os.sep, "/") + ("#" + anchor if anchor else "")
            else:
                ra = remote_anchors(site)
                if ra is None: skipped += 1; continue
                checked += 1
                if path not in ra: broken.append(f"{p}: {u} (missing page on {site})")
                elif anchor and f"{path}#{anchor}" not in ra: broken.append(f"{p}: {u} (missing anchor on {site})")
                continue
        if re.match(r"^(https?:|mailto:|javascript:|data:|#$|//)", u) or u.startswith("#!"): continue
        if not re.search(r"\.(html?|png|jpe?g|svg|gif|pdf|csv|tsv|txt|md|yml|yaml|sh|sbatch|R|py|bib|def|cff|scss|css|js|gmt|tar|gz|rds|lua)$", u.split("#")[0]) and "." not in os.path.basename(u.split("#")[0]) and not u.startswith("#"):
            if os.path.exists(os.path.normpath(os.path.join(base, u.split("#")[0]))): checked += 1; continue   # a resource file without an extension (LICENSE)
        checked += 1
        path, _, anchor = u.partition("#")
        target = p if path == "" else os.path.normpath(os.path.join(base, path.split("?")[0]))
        if path and not os.path.exists(target):
            if os.path.isdir(target) and os.path.exists(os.path.join(target, "index.html")): target = os.path.join(target, "index.html")
            else: broken.append(f"{p}: {u} (missing file)"); continue
        if anchor and target in pages and anchor not in pages[target][1] and not anchor.startswith(("fn", "fnref", "cb", "tbl", "fig", "quarto")):
            broken.append(f"{p}: {u} (missing anchor)")
print(f"checked {checked} links in {len(pages)} pages; {len(broken)} broken" + (f"; {skipped} links to other sites skipped (no anchors.txt)" if skipped else ""))
for b in broken: print("  " + b)
sys.exit(1 if broken else 0)
