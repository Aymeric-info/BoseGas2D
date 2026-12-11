---
name: codemap
description: Locate a physics or numerical notion of the BoseGas2D project (coupling calibration, c↔a, Γ4, K, boson alphabet, exact MPO automaton, slice grading, K_y sectors, refinement, correlators, VUMPS chain, reference values...) in the design notes, the Julia code (wMPS, wMixedBasisMPS, wPEPS) and the tests. Use before reading or changing code about a notion, when asked "where is X", "how is X done", or to explain a mechanism end to end.
argument-hint: "[notion or symbol]"
allowed-tools: Bash(python3 *jlsymbols.py*) Read Grep Glob
---

# Locating a notion

1. Open [concepts.md](concepts.md): one table per theme (conventions, coupling, MPO, state and
   symmetry, refinement, observables, reference numbers). Each row gives the design note, the code
   symbol(s) and the test that pins it down.
2. Get positions with the symbol index (always current, unlike line numbers in notes):
   - `python3 ${CLAUDE_SKILL_DIR}/scripts/jlsymbols.py <regex> [<regex>...]`: definitions (file:line kind name)
   - `python3 ${CLAUDE_SKILL_DIR}/scripts/jlsymbols.py --callers <name>`: where a symbol is used (src and test)
   - `python3 ${CLAUDE_SKILL_DIR}/scripts/jlsymbols.py --exports`: the public API of each package
3. Read only the relevant definition and its docstring (`Read` with offset/limit). `wMPS/src/models.jl`
   is 1500 lines: never read it whole. Its banner comments split it into: coefficients and neighbour
   tables, `@mpoham` models (`LL_D6`, `LL_D8`, `quad_model*`), the exact automaton
   (`boson_alphabet` … `exact_mpo_hamiltonian`), `LL_terms` and the minimal models, one-body
   potentials (trap, Gaussian well).
4. Read the test that pins the behaviour (`*/test/test_*.jl`); it is the ground truth when a note
   disagrees (`docs/00_README.md`).
5. For a notion not in the map, grep both the notes and the code
   (`Grep` over `docs/` and `*/src/`, with the Unicode spelling too: Γ4/Gamma4, µ/μ/mu, χ/chi, ψ/psi,
   ⁺/dagger) and then add a row to `concepts.md`.

Answer with clickable `path:line` references, the chain note → code → test, and the status label
of the claim (verified / derived / estimate / conjecture / read only, see `docs/00_README.md`).

$ARGUMENTS
