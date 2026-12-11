#!/usr/bin/env python3
"""tools/make_v1_issues.py - turn the v1.0 to-do list into GitHub issues (item 12).

In plain words: what remains before v1.0 used to be a file (TODO_v1.0.md) that
went stale. It now lives as GitHub issues in a "v1.0" milestone, one issue per
task, labelled talapas / decision / species / release (and "later" for ideas
that do not block 1.0, kept out of the milestone). This script creates the
labels, the milestone and the issues from tools/v1_issues.json, once. Run it
on a computer where the GitHub CLI is signed in (`gh auth login`); a second
run skips issues whose title already exists.

Usage, from the repository root:  python3 tools/make_v1_issues.py [--dry-run]
"""
import json, os, subprocess, sys
os.environ.update(GH_PAGER="cat", GH_PROMPT_DISABLED="1")   # gh must never page or prompt here
os.chdir(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
REPO = "repos/wcresko/lab_rnaseq_atacseq"
DRY = "--dry-run" in sys.argv
def gh(method, path, data=None):
    if DRY and method != "GET":
        print(f"  would {method} {path}: {data.get('title') or data.get('name')}"); return {"number": 0}
    r = subprocess.run(["gh", "api", "-X", method, f"{REPO}/{path}"] + (["--input", "-"] if data is not None else []),
                       input=json.dumps(data) if data is not None else None, capture_output=True, text=True)
    if r.returncode: sys.exit(f"gh api {method} {path} failed: {r.stderr.strip()}")
    return json.loads(r.stdout or "null")
labels = {"talapas": ("0e8a16", "Needs a session on Talapas"), "decision": ("d93f0b", "A choice for the PI"),
          "species": ("5319e7", "Species preparation"), "release": ("1d76db", "Release steps"),
          "later": ("c5def5", "Not blocking 1.0")}
have = {l["name"] for l in gh("GET", "labels?per_page=100")}
for name, (colour, desc) in labels.items():
    if name not in have: gh("POST", "labels", {"name": name, "color": colour, "description": desc})
ms = [m for m in gh("GET", "milestones?state=all&per_page=100") if m["title"] == "v1.0"]
num = ms[0]["number"] if ms else gh("POST", "milestones", {"title": "v1.0",
      "description": "The first validated run on Talapas, release defaults chosen, v1.0.0 tagged."})["number"]
titles = {i["title"] for p in range(1, 4) for i in gh("GET", f"issues?state=all&per_page=100&page={p}")}
for it in json.load(open("tools/v1_issues.json", encoding="utf-8")):
    if it["title"] in titles: print(f"  exists  {it['title']}"); continue
    data = {"title": it["title"], "body": it["body"] + "\n\n(From `tools/v1_issues.json`, which replaced TODO_v1.0.md.)", "labels": it["labels"]}
    if "later" not in it["labels"]: data["milestone"] = num
    r = gh("POST", "issues", data); print(f"  #{r['number']}  {it['title']}")
print("done: https://github.com/wcresko/lab_rnaseq_atacseq/milestone/" + str(num))
