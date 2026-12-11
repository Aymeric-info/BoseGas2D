---
name: test-loop
description: Run Julia tests of a BoseGas2D package (wMPS, wMixedBasisMPS, wPEPS) and iterate edit → test → diagnose → fix until green, with a bounded number of iterations. Use whenever code changes need checking, a test fails, the user says "make the tests pass", "run the tests", "check E2", or after implementing anything in a package.
argument-hint: "<package> [test-file patterns...] [--max N]"
allowed-tools: Bash(julia *) Read Grep Glob Edit Write
---

# Test loop

## Commands
- Targeted (fast: no fresh environment, shares runtests.jl helpers):
  `julia --project=<pkg> --startup-file=no ${CLAUDE_SKILL_DIR}/scripts/jltest.jl <pkg> <pattern...>`
  (`--list` lists test files; no pattern = all files except those needing test-only deps such as Aqua).
- Full, authoritative (fresh test env, includes Aqua): `julia --project=<pkg> -e 'using Pkg; Pkg.test()'`
  (`WMPS_SLOW_TESTS=true` adds the slow `LL_D8` tests in wMPS).
- Environment not instantiated: `julia --project=<pkg> -e 'using Pkg; Pkg.instantiate()'`
  (wMPS needs the `dense-blas` MPSKit fork, picked up through `[sources]` on Julia ≥ 1.11).

Cost model: loading wMPS/MPSKit + first-call compilation dominates (≈ 100 s for `test_minimal.jl`,
most of it compilation). So batch: one Julia process for several test files or several checks,
never one process per assertion. For quick numerical probes, write a scratch script that loads the
packages once and prints everything you need. Launch anything longer than ~2 min with
`run_in_background` and keep working; for full suites, delegate to the `test-runner` agent so the
log stays out of the main context.

## Loop (default budget: 5 iterations, or `--max N` in the arguments)
1. **Baseline.** Run the targeted tests for the code you touch *before* editing, so you know which
   failures are yours.
2. **Run** the smallest set of test files that covers the change.
3. **Diagnose from evidence.** Read the first failure in full (expression, evaluated values,
   stack frame in our code). Form one hypothesis and check it with a scratch script if it is not
   obvious. Typical causes here: ComplexF64 vs Float64, µ/c defaults (2.0/1.0) not overridden,
   a missing 1/L_y or 1/√L_y, operators not normal ordered, `expectation_value` normalisation of a
   multi-site cell, a tolerance confused between round-off (1e-13) and physics (1e-4).
4. **Fix one thing**, rerun the same tests, then widen to the neighbouring test files.
5. **Stop** when green, when the budget is spent, or when two iterations in a row make no progress.
   Then report: what failed, the root cause, what changed, and the final pass/fail counts as
   printed.

## Never
- Loosen a tolerance, delete or `@test_skip` an assertion, or change a reference value to make a
  test pass. A tolerance can only change with a written justification (round-off level, measured
  conditioning), and the user decides on reference values (`docs/07`).
- Edit `wMPS/` to make our tests pass: it is upstream code (see `.claude/rules/wmps-upstream.md`).
- Claim "all tests pass" from a targeted run: say which files ran.

## Writing tests (packages of this workspace)
- One test file per roadmap step (`test_E2_twobody.jl`, …) included from `runtests.jl`, each
  checking the exit test of `docs/06` against an exact reference (`docs/07`, closed forms, ED,
  or an independent implementation). No test may need an expensive 2D run.
- Put the reference value, its source and its tolerance next to each other:
  `@test K2 ≈ 0.320195 atol=1e-6   # Mora–Castin, docs/03 test 1`.
- Prefer properties that catch whole classes of bugs: hermiticity, M = 0 reduction to 1D,
  symmetry of Γ4, monomial counts, residual of the automaton, energy invariance under embedding.

$ARGUMENTS
