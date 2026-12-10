#!/bin/bash
# =============================================================================
# preflight.sh - static checks on the workflow itself, before a run or a PR.
#
# In plain words:
#   Checks the workflow files themselves (syntax, config variables, rerun
#   recipes, download links) without any data or cluster, so a broken script or
#   a renamed variable is caught before a submission or a pull request.
#
# Run from anywhere:   bash scripts/preflight.sh
# No Talapas, no data and no conda env needed; R and Python are used when
# present on PATH and skipped otherwise.
#
# 1. bash -n on every shell/sbatch file
# 2. R parse() on every .R file;  python -m py_compile on every .py file
# 3. every config variable a script reads is defined in config/config.sh
# 4. every checkpoint in the run_*_steps.sbatch maps is one a rerun recipe
#    in Troubleshooting.qmd can remove (pattern covers the step number)
# 5. every #SBATCH --account line matches (submit scripts override it anyway)
# 6. every tool / script linked from the site exists
# 7. the Config Reference and symptom tables (per site) are current (tools/config_doc.py --check)
# 8. the Steps/Learn/Reference crosswalk and the per-site glossaries are current (crosswalk.py, glossary_build.py --check)
# 9. bash blocks on the site have a blank line between commands (tools/format_code_blocks.py --check)
# 10. shellcheck (warning level, .shellcheckrc) on every shell file, when shellcheck is installed
# 11. the unit tests in tests/testthat (design helpers, DE engine pieces), when testthat is installed
# 12. VERSION, _variables.yml, references.bib and CHANGELOG.md agree on the version; env lock files
#     are not older than their yml (a warning, not a failure)
# 13. the three Quarto profiles agree with tools/crosslink.lua on which page belongs to which site,
#     every redirect target in _redirects.tsv is a page some profile renders, and no source links a moved page
# Exit 1 on any failure. This is the check CONTRIBUTING.md item 5 asks for.
# =============================================================================
set -uo pipefail
cd "$(dirname "$0")/.." || exit 1
fail=0
ok()  { echo "  ok    $1"; }
bad() { echo "  FAIL  $1"; fail=1; }

echo "== 1. shell syntax"
for f in scripts/*.sh scripts/*.sbatch tools/*.sh tools/*.sbatch validate/*.sh envs/*.sh containers/*.sh config/config.sh config/presets/*.sh; do
  [ -e "$f" ] || continue
  bash -n "$f" 2>/dev/null && ok "$f" || bad "$f (bash -n)"
done

echo "== 2. R and Python syntax"
if command -v Rscript >/dev/null 2>&1; then
  for f in scripts/*.R tools/*.R scripts/templates/*.R; do
    Rscript -e "invisible(parse('$f'))" >/dev/null 2>&1 && ok "$f" || bad "$f (R parse)"
  done
else echo "  (Rscript not on PATH: R parse skipped)"; fi
if command -v python3 >/dev/null 2>&1; then
  for f in scripts/*.py; do
    PYTHONDONTWRITEBYTECODE=1 python3 -I -B -m py_compile "$f" 2>/dev/null && ok "$f" || bad "$f (py_compile)"
  done
else echo "  (python3 not on PATH: py_compile skipped)"; fi

echo "== 3. config variables used by scripts are defined in config/config.sh"
defined=$(grep -oE '^export [A-Z_0-9]+' config/config.sh config/presets/*.sh 2>/dev/null | awk '{print $2}' | sort -u)
# variables sbatch/SLURM/the harness provide, not config.sh
builtin='SLURM_SUBMIT_DIR|SLURM_ARRAY_TASK_ID|SLURM_ARRAY_TASK_MAX|SLURM_CPUS_PER_TASK|SLURM_JOB_ID|SLURM_JOB_NAME|USER|HOME|PATH|PWD|RETICULATE_PYTHON|OMP_NUM_THREADS|TMPDIR|SB_OPTS|BASH_SOURCE'
# command-line switches a script accepts (not config): each script declares its own with a line
#   # preflight: builtin VAR1 VAR2
switches=$(grep -ohE '^# preflight: builtin .*' scripts/* tools/* validate/* 2>/dev/null | sed 's/^# preflight: builtin //' | tr ' ' '\n' | grep -E '^[A-Z_0-9]+$' | sort -u | paste -sd'|' -)
[ -n "${switches}" ] && builtin="${builtin}|${switches}"
used=$( { grep -ohE 'ev[n]?\("[A-Z_0-9]+"' scripts/*.R tools/*.R | grep -oE '[A-Z_0-9]+' ;
          grep -ohE 'Sys\.getenv\("[A-Z_0-9]+"' scripts/*.R tools/*.R report.qmd | grep -oE '"[A-Z_0-9]+"' | tr -d '"' ;
          grep -ohE "ev\(\"[A-Z_0-9]+\"|environ(\.get)?\[?\(?\"[A-Z_0-9]+\"" scripts/*.py | grep -oE '"[A-Z_0-9]+"' | tr -d '"' ;
          grep -ohE '\$\{[A-Z_0-9]+[:}]' scripts/*.sbatch scripts/*.sh tools/*.sh tools/*.sbatch validate/*.sh | grep -oE '[A-Z_0-9]+' ; } | sort -u )
for v in $used; do
  [ ${#v} -ge 3 ] || continue                              # $1, $2, $A: positional/local
  echo "$v" | grep -qE "^(${builtin})$" && continue
  grep -qE "^ *${v}=" scripts/*.sbatch scripts/*.sh tools/*.sh tools/*.sbatch 2>/dev/null && continue   # local shell var
  echo "$defined" | grep -qx "$v" && continue
  # validate/config_test.sh may define test-only overrides of config.sh names only
  bad "variable \$$v is read by a script but not exported in config/config.sh"
done
echo "  checked $(echo "$used" | wc -w) variable names"

echo "== 4. checkpoints have a rerun recipe in Troubleshooting.qmd"
pats=$(grep -oE 'rm -f \$\{(ATAC_|BULK_|BATAC_)?DATA\}/[^` ]+' Troubleshooting.qmd | sed 's/.*}\///' | sort -u)
for ck in $(grep -ohE '="\$\{(ATAC_|BULK_|BATAC_)?DATA\}/[0-9A-Za-z_.]+' scripts/run_R_steps.sbatch scripts/run_ATAC_steps.sbatch scripts/run_bulk_steps.sbatch scripts/run_bulk_atac_steps.sbatch | sed 's/.*}\///'); do
  hit=0; for pat in $pats; do [[ "$ck" == $pat ]] && { hit=1; break; }; done
  [ $hit -eq 1 ] && ok "$ck" || bad "no rerun recipe in Troubleshooting.qmd removes checkpoint $ck"
done

echo "== 5. #SBATCH --account lines (submit scripts pass --account=\${PIRG}; headers are the fallback)"
accts=$(grep -h '^#SBATCH --account=' scripts/*.sbatch tools/*.sbatch 2>/dev/null | sort -u | wc -l)
[ "$accts" -le 1 ] && ok "one fallback account in all headers" || bad "headers disagree on --account: $(grep -h '^#SBATCH --account=' scripts/*.sbatch | sort -u | tr '\n' ' ')"

echo "== 6. files linked for download from the site exist"
# shellcheck disable=SC2046
for f in $(grep -ohE 'href="(\.\./)?(scripts|tools|validate|containers|config|envs)/[^"]+" download' *.qmd $(find guides -name '*.qmd' ! -name '_template.qmd') learn/*.qmd | sed -E 's/href="(\.\.\/)?//;s/" download//' | sort -u); do
  [ -e "$f" ] && ok "$f" || bad "linked but missing: $f"
done

echo
echo "== 7. Config Reference tables generated from config.sh are current"
if command -v python3 >/dev/null 2>&1; then
  if python3 tools/config_doc.py --check; then ok "_config_tables_{sc,bulk}.md and _symptoms_{sc,bulk}.md match config.sh, config_doc_notes.tsv and symptoms.tsv"; else bad "run: python3 tools/config_doc.py (and add notes rows for new variables)"; fi
else echo "  (python3 not on PATH: skipped)"; fi

echo "== 8. Steps / Learn / Reference crosswalk is current"
if command -v python3 >/dev/null 2>&1; then
  if python3 tools/crosswalk.py --check >/tmp/crosswalk_check.txt 2>&1; then ok "every step page has a row in config/crosswalk.tsv and its Connections box is current"; else cat /tmp/crosswalk_check.txt | sed 's/^/  /'; bad "run: python3 tools/crosswalk.py (and add a row for any new step page)"; fi
  if python3 tools/glossary_build.py --check >/tmp/glossary_check.txt 2>&1; then ok "learn/_glossary_{sc,bulk}.md match config/glossary.tsv"; else cat /tmp/glossary_check.txt | sed 's/^/  /'; bad "run: python3 tools/glossary_build.py --site sc; --site bulk"; fi
fi

echo "== 9. bash code blocks on the site are formatted (one blank line between commands)"
if command -v python3 >/dev/null 2>&1; then
  if python3 tools/format_code_blocks.py --check >/tmp/codeblocks_check.txt 2>&1; then ok "every bash block has a blank line between commands"; else cat /tmp/codeblocks_check.txt | sed 's/^/  /'; bad "run: python3 tools/format_code_blocks.py"; fi
fi

echo "== 10. shellcheck"
if command -v shellcheck >/dev/null 2>&1; then
  if shellcheck -S warning scripts/*.sh scripts/*.sbatch tools/*.sh tools/*.sbatch validate/*.sh envs/*.sh containers/*.sh config/config.sh config/presets/*.sh >/tmp/shellcheck_out.txt 2>&1; then ok "no warnings (.shellcheckrc)"; else head -40 /tmp/shellcheck_out.txt | sed 's/^/  /'; bad "shellcheck warnings (fix, or justify with a '# shellcheck disable=' line)"; fi
else echo "  (shellcheck not on PATH: skipped; conda install -c conda-forge shellcheck)"; fi

echo "== 11. unit tests (tests/testthat)"
if command -v Rscript >/dev/null 2>&1 && Rscript -e 'quit(status = !requireNamespace("testthat", quietly = TRUE))' 2>/dev/null; then
  if Rscript tests/run_tests.R >/tmp/tests_out.txt 2>&1; then ok "$(grep -cE '^\[ ?(PASS|OK)' /tmp/tests_out.txt 2>/dev/null || echo '') tests/testthat passed"; else tail -30 /tmp/tests_out.txt | sed 's/^/  /'; bad "tests/testthat failed (Rscript tests/run_tests.R)"; fi
else echo "  (testthat not installed: skipped)"; fi

echo "== 12. version agreement and lock freshness"
v=$(tr -d '[:space:]' < VERSION)
vy=$(grep -E '^version:' _variables.yml | sed -E 's/.*"([^"]+)".*/\1/')
vb=$(grep -A8 'cresko2026pipeline' references.bib | grep -oE 'version=\{[^}]+\}' | sed -E 's/version=\{([^}]+)\}/\1/')
[ "$v" = "$vy" ] && ok "_variables.yml version $vy" || bad "_variables.yml version '$vy' != VERSION '$v'"
[ "$v" = "$vb" ] && ok "references.bib version $vb" || bad "references.bib cresko2026pipeline version '$vb' != VERSION '$v'"
grep -qE "^## \[$v\]" CHANGELOG.md && ok "CHANGELOG.md has a [$v] entry" || bad "CHANGELOG.md has no '## [$v]' entry (learn/contributing#release)"
for y in envs/environment_*.yml; do
  l="${y%.yml}.lock.txt"
  if [ -e "$l" ]; then [ "$y" -nt "$l" ] && echo "  WARN  $y is newer than $l: rebuild the env and run envs/make_lockfiles.sh" || ok "$l current"
  else echo "  WARN  $l missing (envs/make_lockfiles.sh after building the env)"; fi
done

echo "== 13. the two sites: profiles, crosslink filter, redirects, moved pages"
if command -v python3 >/dev/null 2>&1; then
  if python3 tools/site_check.py >/tmp/site_check.txt 2>&1; then ok "$(tail -1 /tmp/site_check.txt)"; else sed 's/^/  /' /tmp/site_check.txt; bad "site layout (tools/site_check.py)"; fi
fi

[ $fail -eq 0 ] && echo "PREFLIGHT OK" || { echo "PREFLIGHT FAILED (see FAIL lines)"; exit 1; }
