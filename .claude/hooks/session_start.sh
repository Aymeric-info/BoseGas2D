#!/bin/bash
# SessionStart: a few lines of workspace state for Claude (git, submodules, Julia env, recent runs).
cd "${CLAUDE_PROJECT_DIR:-$(dirname "$0")/../..}" || exit 0
echo "## Workspace state (session start hook)"
echo "workspace: $(git branch --show-current 2>/dev/null) @ $(git log -1 --format='%h %s' 2>/dev/null)"
st=$(git status --short 2>/dev/null | head -15); [[ -n "$st" ]] && echo "uncommitted in workspace:" && echo "$st"
echo "submodules (+ = checked-out commit differs from the recorded one, - = not initialised):"
git submodule status 2>/dev/null | sed 's/^/  /'
for s in $(git config --file .gitmodules --get-regexp path | awk '{print $2}'); do
  [[ -e "$s/.git" ]] || continue
  b=$(git -C "$s" branch --show-current 2>/dev/null); n=$(git -C "$s" status --short 2>/dev/null | wc -l | tr -d ' ')
  [[ -z "$b" ]] && b="DETACHED HEAD (git switch main before committing)"
  echo "  $s: branch $b, $n uncommitted file(s)"
  [[ -f "$s/Project.toml" && ! -f "$s/Manifest.toml" ]] && echo "    Julia env not instantiated: julia --project=$s -e 'using Pkg; Pkg.instantiate()'"
done
if [[ -s runs/ledger.jsonl ]]; then
  echo "last runs (runs/ledger.jsonl):"
  python3 .claude/skills/log-run/scripts/runlog.py list -n 3 2>/dev/null | sed 's/^/  /'
fi
exit 0
