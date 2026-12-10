#!/usr/bin/env python3
"""tools/site_check.py - the two-site layout is consistent (preflight step 13).

In plain words: every .qmd page must be rendered by the sc profile, the bulk
profile or both, exactly as tools/crosslink.lua assumes (so a cross-site link
is rewritten to the right site); every redirect in _redirects.tsv must point
at a page that some profile renders (or an absolute URL); and no source may
still link a page that moved to the computing handbook. Exit 1 on any failure.
Usage: python3 tools/site_check.py
"""
import glob, os, re, sys, csv
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__))); os.chdir(ROOT)
fail = []
pages = sorted(p for p in glob.glob("*.qmd") + glob.glob("guides/*.qmd") + glob.glob("learn/*.qmd") + glob.glob("learn/species/*.qmd")
               if p not in ("report.qmd", "guides/_template.qmd"))

def render_set(profile):
    """pages a profile renders, from its render list (globs with ! exclusions, in order)"""
    import fnmatch
    text = open(f"_quarto-{profile}.yml", encoding="utf-8").read()
    pats = re.findall(r'^\s+- "([^"]+)"', text.split("render:")[1].split("\n\n")[0].split("site_profile")[0], re.M)
    def hits(pat): return {p for p in pages if fnmatch.fnmatch(p, pat) and (pat.count("/") == p.count("/") or "**" in pat)}
    keep = set()
    for pat in pats:                                   # Quarto: every inclusion first ...
        if not pat.startswith("!"): keep |= hits(pat)
    for pat in pats:                                   # ... then every exclusion, whatever the order
        if pat.startswith("!"): keep -= hits(pat[1:])
    return keep

def lua_site(p):
    """which site tools/crosslink.lua assigns to a page (mirror of site_of)"""
    f = os.path.basename(p)
    if p.startswith("guides/"):
        if f in ("00_stage_check.qmd", "render_report.qmd", "tools.qmd"): return "both"
        return "bulk" if re.match(r"^BA?\d", f) or f.startswith("submit_bulk") else "sc"
    if p in ("bulk_steps.qmd", "learn/bulk_concepts.qmd", "learn/nfcore.qmd"): return "bulk"
    if p == "sc_steps.qmd": return "sc"
    if p in {f"learn/{x}.qmd" for x in ("concepts", "atac_concepts", "other_toolchains", "beyond", "annotation_isoseq", "conserved_elements", "worked_example")}: return "sc"
    if p == "index_root.qmd": return "root"
    return "both"

sc, bulk = render_set("sc"), render_set("bulk")
for p in pages:
    want = lua_site(p)
    got = "root" if p == "index_root.qmd" else ("both" if p in sc and p in bulk else "sc" if p in sc else "bulk" if p in bulk else "none")
    if want != got: fail.append(f"{p}: profiles render it as '{got}', tools/crosslink.lua says '{want}'")
rendered = {("sc/" + p[:-4] + ".html") for p in sc} | {("bulk/" + p[:-4] + ".html") for p in bulk}
for r in csv.reader(open("_redirects.tsv", encoding="utf-8"), delimiter="\t"):
    if not r or r[0].startswith("#") or r[0] == "old": continue
    old, new = r[0], r[1]
    if re.match(r"^https?://", new): continue
    if new.split("#")[0] not in rendered: fail.append(f"_redirects.tsv: {old} -> {new}: no profile renders that page")
moved = "talapas|conda|interactive|git|onboarding|offboarding|data_management|gc3f"
for name in moved.split("|"):                      # the moved pages themselves must be gone (git rm)
    if os.path.exists(f"learn/{name}.qmd"): fail.append(f"learn/{name}.qmd still exists: it moved to the computing handbook (git rm learn/{name}.qmd)")
for p in pages + glob.glob("config/*.tsv"):
    if re.fullmatch(r"learn/(" + moved + r")\.qmd", p): continue
    for m in re.finditer(r"\]\((?:\.\./)?(?:learn/)?(" + moved + r")\.qmd", open(p, encoding="utf-8").read()):
        fail.append(f"{p}: links learn/{m.group(1)}.qmd, which moved to the computing handbook (use {{{{< var core >}}}}/…)")
for f in fail: print("  " + f)
print(f"{len(sc)} sc pages, {len(bulk)} bulk pages, {len(sc & bulk)} shared; {len(fail)} problems")
sys.exit(1 if fail else 0)
