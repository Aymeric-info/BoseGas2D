---
name: log-run
description: Record a numerical run (ground state, calibration, benchmark, ablation) of the BoseGas2D project in the run ledger runs/ledger.jsonl with all its parameters, results and the exact code versions; list or compare past runs. Use after every optimisation or numerical experiment, and when asked "what did we get for...", "compare runs", "which parameters gave...".
argument-hint: "[add|list|show] ..."
allowed-tools: Bash(python3 *runlog.py*) Read
---

# Run ledger

`docs/00` requires: log every run with all its parameters - µ, a, L_y, M, r, wavelet, calibration
recipe, resulting c, d_k, χ, α, Galerkin error, entropies, wall time. The ledger makes every number
traceable: each entry stores the git commit (and a dirty flag) of the workspace and of every submodule.

Tool: `python3 ${CLAUDE_SKILL_DIR}/scripts/runlog.py`

## From a Julia script (preferred)
Have the script print one machine-readable line per run, no JSON package needed:
```julia
println("RUNLOG mu=$μ a=$a Ly=$Ly M=$M r=$r wavelet=D6 recipe=R1p c=$c chi=$χ E=$E galerkin=$err S=$S walltime=$t")
```
then `runlog.py add --from-stdout run.log --step E7 --algo wMixedBasisMPS --note "narrow cylinder, M=2"`.
Keys known as parameters (mu, a, Ly, M, r, chi, c, recipe, cutoff, ...) go to `params`, the rest to
`results`; override with `--param-keys`.

## By hand
`runlog.py add --step E1 --algo wMPS --params mu=1 c=5.90 r=2 chi=64 cutoff=6 --results E=-0.230650 err_rel=1.1e-4 --note "..."`

## Query
- `runlog.py list -n 20 [--step E1] [--where r=3 recipe=R1p] [--cols r,chi,E]`
- `runlog.py show <id-prefix>`

## Rules
- Log failed or diverged runs too, with a note: they are evidence for the ablations.
- Large outputs (states, histories) go next to the ledger in `runs/<id>/` (ignored by git if
  `.h5`, `.jld2`, `.jls`, `.bin`); put their paths in `--file`.
- Commit the code before a run worth keeping, so that the recorded commit is not `+dirty`.

$ARGUMENTS
