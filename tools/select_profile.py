#!/usr/bin/env python3
"""tools/select_profile.py - put the per-site generated includes in place for one render.

In plain words: Config.qmd, Troubleshooting.qmd, Reference.qmd, learn/index.qmd
and learn/glossary.qmd include a table that differs between the single-cell
and the bulk site. Both versions are generated (config_doc.py, crosswalk.py,
glossary_build.py write *_sc.md and *_bulk.md); this script copies the one for
the site about to be rendered to the fixed name the page includes. Run by
tools/render_all.sh before `quarto render --profile <site>`; run it yourself
before a bare `quarto render --profile sc`.
Usage: python3 tools/select_profile.py sc|bulk
"""
import os, shutil, sys
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__))); os.chdir(ROOT)
site = sys.argv[1] if len(sys.argv) > 1 else ""
if site not in ("sc", "bulk"): sys.exit("usage: python3 tools/select_profile.py sc|bulk")
PAIRS = [("_config_tables", ""), ("_symptoms", ""), ("_crosswalk", ""), ("_crosswalk", "learn/"), ("_glossary", "learn/")]
for stem, d in PAIRS:
    src, dst = f"{d}{stem}_{site}.md", f"{d}{stem}.md"
    if not os.path.exists(src): sys.exit(f"missing {src}: run the generator first (tools/render_all.sh does)")
    shutil.copyfile(src, dst)
open(".site_profile", "w").write(site + "\n")
print(f"includes selected for the {site} site: " + ", ".join(f"{d}{s}.md" for s, d in PAIRS))
