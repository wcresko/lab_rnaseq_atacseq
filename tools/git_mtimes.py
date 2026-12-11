#!/usr/bin/env python3
"""tools/git_mtimes.py - set each page's file time to its last git commit (item 8).

In plain words: every page shows "Modified <date>", which Quarto reads from the
file's modification time. After a fresh clone, or in the GitHub Action that
publishes the sites, every file has the same time, so every page would claim
it changed today. This sets each tracked .qmd/.md file's time to the date of
the last commit that touched it. Files with uncommitted changes keep their
own time (they really did change). Run by tools/render_all.sh before the
renders; needs the full history (the publish workflow checks out with
fetch-depth: 0). Without git it does nothing.
Usage: python3 tools/git_mtimes.py
"""
import os, subprocess, sys
root = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
os.chdir(root)
def git(*a):
    return subprocess.run(["git", *a], capture_output=True, text=True).stdout
if not git("rev-parse", "--is-inside-work-tree").strip() == "true":
    print("not a git checkout: file times left as they are"); sys.exit(0)
if git("rev-parse", "--is-shallow-repository").strip() == "true":
    print("shallow clone: file times left as they are (check out with fetch-depth: 0)"); sys.exit(0)
dirty = set(git("diff", "--name-only", "HEAD").split())
files = [f for f in git("ls-files", "*.qmd", "*.md").split("\n") if f and not f.startswith("docs/")]
# one pass over the log: the first time a file appears (newest first) is its last change
last = {}
want = set(files)
stamp = None
for line in git("log", "--format=@%ct", "--name-only", "--", *files).split("\n"):
    if line.startswith("@"):
        stamp = int(line[1:])
    elif line and line in want and line not in last:
        last[line] = stamp
n = 0
for f, t in last.items():
    if f in dirty or not os.path.exists(f):
        continue
    os.utime(f, (t, t)); n += 1
print(f"file times set from git for {n} pages ({len(dirty & want)} with uncommitted changes kept)")
