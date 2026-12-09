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
# 7. the Config Reference tables are current (tools/config_doc.py --check)
# 8. the Steps/Learn/Reference crosswalk is current (tools/crosswalk.py --check)
# Exit 1 on any failure. This is the check CONTRIBUTING.md item 5 asks for.
# =============================================================================
set -uo pipefail
cd "$(dirname "$0")/.."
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
    python3 -I -m py_compile "$f" 2>/dev/null && ok "$f" || bad "$f (py_compile)"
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
for f in $(grep -ohE 'href="(\.\./)?(scripts|tools|validate|containers|config|envs)/[^"]+" download' *.qmd $(ls guides/*.qmd | grep -v _template) learn/*.qmd | sed -E 's/href="(\.\.\/)?//;s/" download//' | sort -u); do
  [ -e "$f" ] && ok "$f" || bad "linked but missing: $f"
done

echo
echo "== 7. Config Reference tables generated from config.sh are current"
if command -v python3 >/dev/null 2>&1; then
  if python3 tools/config_doc.py --check; then ok "_config_tables.md matches config.sh and config_doc_notes.tsv"; else bad "run: python3 tools/config_doc.py (and add notes rows for new variables)"; fi
else echo "  (python3 not on PATH: skipped)"; fi

echo "== 8. Steps / Learn / Reference crosswalk is current"
if command -v python3 >/dev/null 2>&1; then
  if python3 tools/crosswalk.py --check >/tmp/crosswalk_check.txt 2>&1; then ok "every step page has a row in config/crosswalk.tsv and its Connections box is current"; else cat /tmp/crosswalk_check.txt | sed 's/^/  /'; bad "run: python3 tools/crosswalk.py (and add a row for any new step page)"; fi
fi

[ $fail -eq 0 ] && echo "PREFLIGHT OK" || { echo "PREFLIGHT FAILED (see FAIL lines)"; exit 1; }
