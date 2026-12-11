---
name: bump
description: Commit changes made inside a submodule (wMixedBasisMPS, wPEPS) and record the new submodule version in the BoseGas2D workspace - the two-commit workflow of the README - then push if asked.
argument-hint: "<submodule> [commit message]"
disable-model-invocation: true
allowed-tools: Bash(git submodule status*) Bash(git status*) Bash(git -C * status*) Bash(git -C * branch*) Bash(git -C * diff*) Bash(git -C * log*)
---

# Commit a submodule change and record it in the workspace

## Current state
```!
git submodule status
for s in wMixedBasisMPS wPEPS wMPS; do echo "--- $s: $(git -C $s branch --show-current || true)"; git -C $s status --short | head -20; done
git status --short | head -20
```

## Procedure for `$0`
1. `$0` must not be `wMPS`: it points to the upstream repository, which we cannot push to. To change
   wMPS, fork it first (README, "Adding an algorithm"), then come back.
2. In the submodule: if on a detached HEAD, `git -C $0 switch main` (check that this does not drop
   commits: compare `git -C $0 log --oneline -3 HEAD` and `main`). Review `git -C $0 diff`.
   Propose the commit to the user: the files to stage (never `Manifest.toml`) and the message, in
   wMPS style: one short lowercase line saying what changed, no body, **no Co-Authored-By line**.
   Commit only once the user agrees.
3. Run that package's targeted tests once more if the code changed since they last passed.
4. In the workspace: `git add $0` (plus any `docs/` or `runs/ledger.jsonl` change that belongs to
   the same piece of work) and commit `Bump $0: <summary>` (proposed together with step 2).
5. Push only if the user asked: `git push --recurse-submodules=on-demand` pushes the submodule
   commit before the workspace commit that records it.

Show the two commits (`git -C $0 log -1 --stat`, `git log -1 --stat`) at the end.

$ARGUMENTS
