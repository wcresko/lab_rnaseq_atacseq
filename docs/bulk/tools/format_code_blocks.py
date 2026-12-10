#!/usr/bin/env python3
"""tools/format_code_blocks.py - one blank line between commands in bash blocks.

In plain words:
  Rewrites every ```bash (or ```sh) block in the site's .qmd pages so that
  separate commands are separated by one blank line, which makes a block of
  six commands readable and copyable one at a time. Lines that belong
  together stay together: a comment and the command under it, a command and
  its backslash continuations, a heredoc, an if/for/while/case body, a
  function body, a pipeline continued on the next line (trailing | or &&),
  and an unclosed quote or parenthesis.

Usage, from the repository root:
  python3 tools/format_code_blocks.py          # rewrite in place
  python3 tools/format_code_blocks.py --check  # exit 1 if any page would change
"""
import glob, os, re, sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
os.chdir(ROOT)
CHECK = "--check" in sys.argv
FENCE = re.compile(r"^(\s*)(`{3,})\s*(\{?\.?)(bash|sh)\b")
OPEN_KW = re.compile(r"^\s*(if|for|while|until|case|select)\b")
CLOSE_KW = re.compile(r"^\s*(fi|done|esac)\b")
FUNC = re.compile(r"^\s*(function\s+\w+|\w+\s*\(\))\s*\{?\s*$")

def open_quote_or_paren(text):
    """True while a single quote, double quote or parenthesis opened in text is not closed"""
    q, depth, i = None, 0, 0
    while i < len(text):
        c = text[i]
        if q:
            if c == "\\" and q == '"':
                i += 2; continue
            if c == q:
                q = None
        elif c == "\\":
            i += 2; continue
        elif c in "'\"":
            q = c
        elif c == "#" and (i == 0 or text[i-1] in " \t\n"):
            j = text.find("\n", i)
            i = len(text) if j < 0 else j
            continue
        elif c == "(":
            depth += 1
        elif c == ")":
            depth = max(0, depth - 1)
        i += 1
    return q is not None or depth > 0

def units(lines):
    """split a block's lines into units that must stay together"""
    out, cur, i = [], [], 0
    depth, heredoc, pending_comment = 0, None, []
    while i < len(lines):
        ln = lines[i]
        s = ln.strip()
        if heredoc is not None:
            cur.append(ln)
            if s == heredoc:
                heredoc = None
                if depth == 0:
                    out.append(cur); cur = []
            i += 1; continue
        if s == "":
            # blank: end the current unit if nothing is open
            if cur and depth == 0:
                out.append(cur); cur = []
            i += 1; continue
        if s.startswith("#") and depth == 0 and not cur:
            cur.append(ln); i += 1; continue           # comment attaches to the next command
        cur.append(ln)
        m = re.search(r"<<-?\s*['\"]?(\w+)['\"]?", s)
        if m and not s.startswith("#"):
            heredoc = m.group(1); i += 1; continue
        if OPEN_KW.match(s) and not re.search(r"\b(fi|done|esac)\s*;?\s*$", s):
            depth += 1
        elif FUNC.match(s) or (s.endswith("{") and depth == 0 and not s.startswith("#")):
            depth += 1
        elif CLOSE_KW.match(s) or s == "}" or s.startswith("} "):
            depth = max(0, depth - 1)
        cont = s.endswith("\\") or s.endswith("|") or s.endswith("&&") or s.endswith("||") or s.endswith("(")
        # an unclosed quote or parenthesis anywhere in the unit so far keeps it open
        if open_quote_or_paren("\n".join(cur)):
            cont = True
        if not cont and depth == 0:
            out.append(cur); cur = []
        i += 1
    if cur:
        out.append(cur)
    return out

def reflow(block):
    us = units(block)
    out = []
    for k, u in enumerate(us):
        if k:
            out.append("")
        out.extend(u)
    return out

def process(text):
    lines = text.split("\n")
    res, i, changed = [], 0, False
    while i < len(lines):
        m = FENCE.match(lines[i])
        if not m:
            res.append(lines[i]); i += 1; continue
        indent, ticks = m.group(1), m.group(2)
        res.append(lines[i]); i += 1
        block = []
        while i < len(lines) and not re.match(r"^\s*" + ticks + r"\s*$", lines[i]):
            block.append(lines[i]); i += 1
        # strip the common indent (blocks inside list items), reflow, put it back
        strip = [b[len(indent):] if b.startswith(indent) else b.lstrip() if b.strip() == "" else b for b in block]
        new = reflow([b.rstrip() for b in strip])
        new = [(indent + b) if b else "" for b in new]
        if new != [b.rstrip() for b in block]:
            changed = True
        res.extend(new)
        if i < len(lines):
            res.append(lines[i]); i += 1
    return "\n".join(res), changed

pages = sorted(p for p in glob.glob("*.qmd") + glob.glob("guides/*.qmd") + glob.glob("learn/*.qmd") + glob.glob("learn/species/*.qmd"))
touched = []
for p in pages:
    t = open(p, encoding="utf-8").read()
    new, ch = process(t)
    if ch:
        touched.append(p)
        if not CHECK:
            open(p, "w", encoding="utf-8").write(new)
if CHECK:
    for p in touched: print("UNFORMATTED:", p)
    print("CODEBLOCKS-OK" if not touched else "CODEBLOCKS-FAIL: run python3 tools/format_code_blocks.py")
    sys.exit(1 if touched else 0)
print(f"reformatted {len(touched)} pages: " + " ".join(touched))
