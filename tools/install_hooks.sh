#!/bin/bash
# =============================================================================
# tools/install_hooks.sh - an optional git pre-commit hook (item 14).
#
# In plain words:
#   Installs a hook that runs the fast generated-file checks before every
#   commit: the Config Reference and symptom tables, the crosswalk and
#   Connections boxes, the per-site glossaries and the bash-block format. When
#   one is stale the commit stops and tells you the command that fixes it, so
#   preflight (and the GitHub check) does not fail later. It takes a second or
#   two. Skip it once with `git commit --no-verify`; remove it with
#   `rm .git/hooks/pre-commit`.
#
# Usage, from the repository root, once per clone:  bash tools/install_hooks.sh
# =============================================================================
set -euo pipefail
cd "$(dirname "$0")/.."
hook=.git/hooks/pre-commit
[ -d .git/hooks ] || { echo "not the root of a git clone"; exit 1; }
cat > "${hook}" <<'HOOK'
#!/bin/bash
# installed by tools/install_hooks.sh: fast checks of the generated files
cd "$(git rev-parse --show-toplevel)" || exit 1
fail=0
run() { "$@" >/dev/null 2>&1 || { echo "pre-commit: stale; run: ${*/--check/}"; fail=1; }; }
run python3 tools/config_doc.py --check
run python3 tools/crosswalk.py --check
run python3 tools/glossary_build.py --site sc --check
run python3 tools/glossary_build.py --site bulk --check
run python3 tools/format_code_blocks.py --check
[ "${fail}" = 0 ] || echo "pre-commit: fix the above (or git commit --no-verify to skip once)"
exit "${fail}"
HOOK
chmod +x "${hook}"
echo "installed ${hook}"
