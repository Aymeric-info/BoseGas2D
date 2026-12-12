# BoseGas2D: guide for Claude

Ground state (T = 0) of the 2D Bose gas with contact repulsion on an infinite cylinder R × [0, L_y]:
Daubechies scaling functions in x (wavelet MPS, Kaplan & Tilloy arXiv:2606.23823), plane waves in y
(mixed basis, Motruk et al. arXiv:1512.03318). Julia + MPSKit. Supervisor: A. Tilloy.
Status: the pipeline E0–E9 of `docs/06` is implemented and tested in `wMixedBasisMPS` (calibration
a → c, certified slice-graded MPO, ground states, embeddings); first ground states of the interacting
gas and a production grid at desktop scale exist (L_y ≤ 4ξ, M ≤ 3, χ ≤ 64; `notebooks/cylinder.ipynb`,
`production.ipynb`), and the refinement in x works at any M (`refinement.ipynb`, with the ablations
A2, A3, A9, A11). Wider cylinders and larger χ need a compute node.

## Where things are
| path | what | may I edit? |
|---|---|---|
| `docs/` | design notes `00`–`09` (start with `docs/00_README.md`), `bibliography.md` | yes, with care (`.claude/rules/docs.md`) |
| `wMixedBasisMPS/` | submodule, our 2D mixed-basis MPS package (to build, reusing wMPS) | yes: main work goes here |
| `wPEPS/` | submodule, separate PEPS exploration (not part of the MPS roadmap) | yes, if asked |
| `wMPS/` | submodule, upstream 1D wavelet MPS package (mollykaplan/wMPS) | **no**: read and reuse only |
| `notebooks/` | every study and figure (never inside the algorithm repos); `<study>/` holds its run script, `runlib.jl` the shared output helpers | yes |
| `runs/ledger.jsonl` | one line per numerical run (`/log-run`) | append only |
| `../knowledge/` | outside the repo, not versioned: papers, courses, French source notes (`Passage_2D_*.pdf`, the origin of `docs/`) | add downloads |

## The rules that shape the code (details in `docs/00`, `01`, `02`, `05`)
1. **The model is set by the 2D scattering length a, never by a bare c.** c is the output of a
   two-body calculation, recomputed for every (r, M, L_y), including inside refinement loops.
2. **The MPO is graded by slices** (exact rank 36 + 104M); grading by sites costs ∝ M².
3. **Entanglement is the wall**: K_y symmetry, real tensors (Float64), mode order (0, +1, −1, +2, …)
   from day one.
4. Conventions: ħ = 2m = 1, µ = 1 (ξ = 1), Δx = 2^-r; c ψ†ψ†ψψ ↔ potential 2c δ; H_code = 2^r H;
   interaction ∝ 1/L_y, plane waves 1/√L_y; momentum conservation **without modulo**; normal-ordered
   on-site operators only. One constant in one place.
5. No brick is used before it passes a test against an exact reference (`docs/07`). No test needs
   an expensive 2D run. Reported energies come from a certified MPO (residual ≤ 1e-12), in 1D
   from `exact_model(model)`.
6. One change at a time (ablations must stay readable). Log every run with all its parameters.
7. Claims carry a status label: **verified** (two independent codes or exact), **derived**,
   **estimate**, **conjecture**, **read only**. Do not upgrade a label without evidence.
8. When a note and a test disagree, trust the test, then fix the note or record it in `docs/09`.

## Commands
```bash
# Julia environment (once per machine; Manifest.toml is not committed)
julia --project=wMPS -e 'using Pkg; Pkg.instantiate()'
# Targeted tests (shares runtests.jl helpers, no fresh env): ≈100 s for test_minimal, mostly compilation
julia --project=wMPS --startup-file=no .claude/skills/test-loop/scripts/jltest.jl wMPS minimal u1
# Same for our package: ≈15 min for everything, almost all of it compilation; name files to go faster
julia --project=wMixedBasisMPS --startup-file=no .claude/skills/test-loop/scripts/jltest.jl wMixedBasisMPS terms automaton
# Runs of a study (one JSON line per state in runs/<study>/runs.jsonl, RUNLOG lines for the ledger)
BLAS_THREADS=2 julia --project=notebooks --startup-file=no notebooks/cylinder/runs.jl chi 2.0 1 2 16 24 32
# Several runs: one at a time, light load (the user's PC is also his desk)
printf 'chi 2.0 1 2 16 24 32\nclimb 2.0 2 2 32\n' | bash notebooks/queue.sh cylinder
# Notebooks are executed with the local Python environment
.venv/Scripts/python -m jupyter nbconvert --to notebook --execute --inplace notebooks/cylinder.ipynb
# Full suite (authoritative; WMPS_SLOW_TESTS=true adds LL_D8)
julia --project=wMPS -e 'using Pkg; Pkg.test()'
# Where is a symbol defined / used
python3 .claude/skills/codemap/scripts/jlsymbols.py exact_mpo LL_terms
python3 .claude/skills/codemap/scripts/jlsymbols.py --callers boson_alphabet
# Literature
python3 .claude/skills/papers/scripts/arxiv.py search "mixed real momentum space DMRG bosons"
python3 .claude/skills/papers/scripts/arxiv.py src 2606.23823     # LaTeX source → grep formulas
# Run ledger
python3 .claude/skills/log-run/scripts/runlog.py list --step E1
```
Julia startup and MPSKit compilation dominate: batch checks in one process, launch anything over
~2 min in the background, never one Julia process per assertion.

## Skills and agents (in `.claude/`)
| use | for |
|---|---|
| `/codemap <notion>` | notion → design note → code symbol → test (`concepts.md` + symbol index) |
| `/papers <question>` | arXiv / Semantic Scholar search, PDF and LaTeX download, citing, `docs/bibliography.md` |
| `/test-loop <pkg> [files]` | run tests and iterate fix → test until green (bounded, never weakens tests) |
| `/step E<n>` | one roadmap step end to end: notes → tests first → implement → review → log → update notes |
| `/log-run` | append a run to `runs/ledger.jsonl` (params, results, git commits of every submodule) |
| `/bump <submodule>` | commit in the submodule, then record it in the workspace |
| `/retro` | end of session: turn lessons into edits of this file, rules, skills, concept map |
| agent `physics-reviewer` | adversarial review of prefactors, conventions, tests; after each step |
| agent `literature-scout` | broad literature survey that keeps abstracts out of the main context |
| agent `test-runner` | full or slow suites and long scripts, returns only a summary |

Hooks: a session-start summary (git and submodule state, Julia env, last runs); a parse check after
each `.jl` edit; a guard that blocks pushes from `wMPS` and asks before destructive git or `rm -r`.
Path-scoped rules load with the files they cover: `.claude/rules/julia.md`, `docs.md`,
`wmps-upstream.md`; `gotchas.md` is always loaded.

## Code structure and style (wMixedBasisMPS, wPEPS): follow wMPS
- **Layout like wMPS, loosely**: `Project.toml` with `[compat]` (and `[sources]` for the MPSKit fork
  and `../wMPS`), `src/<Package>.jl` with Imports / Exports / Includes sections, one source file per
  theme (as `models.jl`, `refinement.jl`, `correlators.jl`), `test/runtests.jl` with one
  `test_<theme>.jl` per theme, `examples/` with its own environment, `data/` for coefficients.
  Where a better structure is clearly better (e.g. a file per roadmap brick), do better: say why.
- **Comments as in wMPS: few, and only the non-obvious.** Explain *why* (a convention, a
  prefactor, a numerical trap, the reason for a tolerance), never *what* the next line does.
  Section banners `####…` + `#Title` to split long files. The documentation lives in docstrings:
  signature, what is computed, conventions and units, what is returned (see `wMPS/src/finite.jl`).
  No commented-out code, no change-log comments, no "added for step E3" notes.

## Git and submodules
- **Commits in a submodule are written like wMPS's**: one short line, lowercase, what changed
  (`more optimal correlator functions`, `all energy evaluations with exact MPO, and new finite chain
  plots`). No body unless really needed, **no Co-Authored-By / Claude attribution line**.
- **Few, meaningful commits**: one per coherent piece of work (a big job is one commit when it is
  done and tested, not one per edit). **Always propose before committing**: the files, and the
  message; commit only after the user agrees. Same for pushing.
- Changing an algorithm takes two commits: one in the submodule, one in the workspace that records
  it (`/bump`). Submodules are on a detached HEAD after an update: `git switch main` first.
- Push with `git push --recurse-submodules=on-demand`. Never push from `wMPS/` (upstream).
- Never commit `Manifest.toml`.

## Working with Claude here
- The user writes in French: answer in French. Code, docstrings, notes, commit messages: English,
  in the concise style of `docs/`.
- For a physics claim, give the source (note section, paper with equation number, test name or run
  id). Separate what was computed from what is estimated.
- Before deciding something listed in `docs/09` "Decisions pending", ask: those belong to the user
  and the supervisor.
- Keep this file short: put details in `.claude/rules/` or a skill (`/retro` maintains them).
