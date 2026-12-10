#!/usr/bin/env python3
"""tools/redirects.py - redirect pages for every URL of the one-site layout (before v0.13).

In plain words:
  Until v0.12 the site lived at the root of docs/ (…/lab_scRNAseq_workflow/Steps.html);
  from v0.13 there are two sites, docs/sc/ and docs/bulk/, and a one-page
  landing at the root. Bookmarks, the lab's Slack history and the workshop
  still point at the old URLs, so this script writes a small HTML page at
  every old path that sends the browser to the new one (a meta refresh plus a
  line of JavaScript that carries the #anchor along). The map is
  _redirects.tsv (old path, new URL); a page that moved to the computing
  handbook points there. Run by tools/render_all.sh after the three renders.

Usage: python3 tools/redirects.py [--check]      (--check: every target exists; exit 1 otherwise)
"""
import csv, os, sys, re, urllib.parse
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
os.chdir(ROOT)
CHECK = "--check" in sys.argv
rows = [r for r in csv.reader(open("_redirects.tsv", encoding="utf-8"), delimiter="\t") if r and not r[0].startswith("#") and r[0] != "old"]
TEMPLATE = """<!DOCTYPE html>
<html lang="en"><head><meta charset="utf-8">
<title>Moved: {title}</title>
<meta name="robots" content="noindex">
<link rel="canonical" href="{new}">
<meta http-equiv="refresh" content="0; url={new}">
<script>location.replace({new_js} + location.hash);</script>
</head><body>
<p>This page moved to <a href="{new}">{new}</a>.</p>
</body></html>
"""
bad = 0; n = 0
for old, new in (r[:2] for r in rows):
    old = old.lstrip("/")
    target = new
    if not re.match(r"^https?://", new):      # a site-relative target: check it exists in docs/
        local = os.path.join("docs", new.split("#")[0])
        if not os.path.exists(local):
            print(f"  FAIL  {old} -> {new}: target missing in docs/"); bad = 1; continue
        # the redirect page lives at docs/<old>; make the target relative to it
        target = os.path.relpath(local, os.path.dirname(os.path.join("docs", old))).replace(os.sep, "/") + ("#" + new.split("#")[1] if "#" in new else "")
    if CHECK: n += 1; continue
    p = os.path.join("docs", old)
    os.makedirs(os.path.dirname(p), exist_ok=True)
    open(p, "w", encoding="utf-8").write(TEMPLATE.format(title=old, new=target, new_js=repr(target)))
    n += 1
print(("checked" if CHECK else "wrote") + f" {n} redirect pages")
sys.exit(bad)
