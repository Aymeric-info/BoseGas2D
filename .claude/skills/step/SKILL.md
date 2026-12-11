---
name: step
description: Carry out one step of the BoseGas2D roadmap (E0 to E10 in docs/06) end to end - read the notes, write the exit tests first, implement, iterate until the tests pass, log the runs, update the notes. Use when the user says "do E2", "start step E3", "next step of the roadmap", or asks to implement a brick of the 2D code.
argument-hint: "<E0..E10> [extra instructions]"
disable-model-invocation: true
---

# Roadmap step $0

## 0. Situate
- Read the row of $0 in `docs/06_roadmap_and_ablations.md` (goal, exit test) and its "Pitfalls".
- Read every note the row points to (e.g. E2 → `docs/02`, `docs/03`; E4 → `docs/05`), the relevant
  values in `docs/07`, and `docs/09_open_points.md` for pending decisions that affect this step.
- Check what exists: `git -C wMixedBasisMPS log --oneline | head`, the package layout, and the
  `/codemap` entries for the notions involved. Reuse wMPS (`boson_alphabet`, `exact_mpo_data`, …)
  rather than rewriting.
- Check the previous steps' tests still pass (the roadmap is cumulative).
- If a **must** point or a pending decision blocks the step, stop and ask the user (one precise
  question with the options), instead of choosing silently.

## 1. Plan (short, shown to the user)
Files to create or change, the public functions with their signatures, the tests with their exact
references and tolerances, and what will be logged. Wait for approval if the step is large (E3+).

## 2. Tests first
Write `test/test_$0_<topic>.jl` with the exit test of `docs/06` and the relevant checks of the
notes, against exact references. Run it and see it fail for the right reason.

## 3. Implement → `/test-loop`
Implement in small increments. Respect `CLAUDE.md` (a in / c out, Float64, one constant in one
place, normal order, certified MPO for reported energies) and the wMPS layout and style: one
source file per theme, docstrings carry the documentation, comments only for the non-obvious why.
After each increment run the step's tests and the neighbouring ones.

## 4. Review
Ask the `physics-reviewer` agent to review the diff against the conventions before declaring the
step done. Fix what it confirms; discuss what it flags as doubtful.

## 5. Record
- Log every numerical run with `/log-run` (all parameters of `docs/00` "Working principles").
- Update the notes: status labels (a value checked by two codes becomes **verified**), new numbers
  in `docs/07`, new decisions or contradictions in `docs/09`. Never silently change a target value.
- Update `.claude/skills/codemap/concepts.md`: replace "(to write, $0)" with the real symbols.
- Propose the commit (files + one-line wMPS-style message, no attribution line) when the step is
  done and tested; commit with `/bump` only once the user agrees. A step is usually one commit.

## 6. Report
Exit test: passed or not, with the numbers next to their targets. What remains open. The next step.

$ARGUMENTS
