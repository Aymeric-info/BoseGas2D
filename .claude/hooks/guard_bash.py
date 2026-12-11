#!/usr/bin/env python3
"""PreToolUse (Bash) guard for the BoseGas2D workspace.

deny: pushing from wMPS (upstream repository mollykaplan/wMPS, not ours: fork first, see README)
ask:  commands that can lose work in a submodule or in the shared data, and workspace pushes
      (to check the submodule commits are pushed too).
"""
import json
import os
import re
import sys

d = json.load(sys.stdin)
cmd = (d.get("tool_input") or {}).get("command", "")
cwd = d.get("cwd") or os.getcwd()


def decide(decision, reason):
    print(json.dumps({"hookSpecificOutput": {"hookEventName": "PreToolUse",
                                             "permissionDecision": decision,
                                             "permissionDecisionReason": reason}}))
    sys.exit(0)


in_wmps = (os.path.basename(os.path.normpath(cwd)) == "wMPS" or "/wMPS/" in cwd + "/"
           or re.search(r"\bcd\s+[^;&|]*wMPS\b", cmd) or re.search(r"git\s+-C\s+\S*wMPS\b", cmd))

if re.search(r"\bgit\b[^;&|]*\bpush\b", cmd):
    if in_wmps and "--recurse-submodules" not in cmd:
        decide("deny", "wMPS tracks the upstream repository mollykaplan/wMPS, which we cannot push to. "
                       "Fork it and point the submodule to the fork first (README, 'Adding an algorithm').")
    decide("ask", "Push: make sure each changed submodule's commit is pushed before the workspace commit "
                  "that records it (or use `git push --recurse-submodules=on-demand`).")

dangerous = [
    (r"\bgit\b[^;&|]*\breset\s+--hard\b", "git reset --hard discards uncommitted work"),
    (r"\bgit\b[^;&|]*\bclean\s+-[a-z]*f", "git clean deletes untracked files"),
    (r"\bgit\b[^;&|]*\bcheckout\s+(--\s+)?\.(\s|$)", "git checkout . discards uncommitted work"),
    (r"\bgit\b[^;&|]*\brestore\b(?![^;&|]*--staged)", "git restore discards uncommitted work"),
    (r"\bgit\b[^;&|]*\bsubmodule\s+(deinit|update\b[^;&|]*--force)", "this can drop local submodule changes"),
    (r"\bgit\b[^;&|]*\bstash\s+(drop|clear)\b", "dropping stashes loses work"),
    (r"\brm\s+-[a-zA-Z]*r[a-zA-Z]*\b[^;&|]*(docs|data|knowledge|runs|wMPS|wPEPS|wMixedBasisMPS|\.claude)\b",
     "recursive delete in a tracked or shared folder"),
]
for pat, why in dangerous:
    if re.search(pat, cmd):
        decide("ask", why)
sys.exit(0)
