# Briefing: 2D Bose gas on a cylinder with wavelet MPS

These notes calibrate you on the directions we follow. They are not a spec: implementation choices are yours unless a point is marked **must**. When a note and a test disagree, trust the test and tell us.

## Goal
Ground state (T = 0) of the 2D Bose gas with contact repulsion on an infinite cylinder R × [0, L_y]. Daubechies scaling functions (wMPS, Kaplan & Tilloy, arXiv:2606.23823) in x, plane waves in y (mixed basis of Motruk et al., arXiv:1512.03318). Start from the 1D package `../wMPS` (Julia, MPSKit `dense-blas` fork), and reuse its machinery rather than rewriting it.

## Three rules that shape the code
1. **The model is defined by the 2D scattering length a, never by the bare coupling c.** c is an output of a two-body calculation, recomputed for every (r, M, L_y). → `02`, `03`
2. **The MPO stays small if the automaton is graded by slices.** Exact rank 36 + 104M; grading by sites costs ∝ M². → `05`
3. **The real wall is entanglement** (area law in L_y). Use K_y symmetry, real tensors and the mode order (0, +1, −1, +2, −2, …) from day one. → `04`

## Files
| file | content |
|---|---|
| `01_conventions_and_hamiltonian.md` | units, prefactors, the projected Hamiltonian H_{r,M} |
| `02_coupling_regularisation.md` | why c must run, H_M as regulator, calibration recipes, validity window |
| `03_two_body_calculator.md` | the c ↔ a calculator: formulas, numerical traps, exit tests |
| `04_mps_representation.md` | chain layout, spaces, symmetries, the k = 0 site, entanglement budget |
| `05_cylinder_mpo.md` | term list and slice-graded exact automaton |
| `06_roadmap_and_ablations.md` | steps E0–E10 with exit tests, ablations, budget |
| `07_reference_values.md` | every numerical target in one place |
| `08_mpskit_and_diagnostics.md` | MPSKit practicalities, extrapolation, cheap diagnostics |
| `09_open_points.md` | pending decisions, inconsistencies, deferred and discarded ideas |

## Working principles
- No brick is used before it passes a test against an exact reference. No test depends on an expensive 2D run.
- Report energies evaluated with a certified MPO (residual ≤ 1e-12 on all terms).
- One change at a time, so that ablations stay readable.
- Log every run with all its parameters: µ, a, L_y, M, r, wavelet, calibration recipe, resulting c, d_k, χ, α, Galerkin error, entropies, wall time.

## Status of the claims in these notes
No MPS of the interacting 2D gas has been run yet. A first version of the code exists and is validated on a quadratic toy model that is exactly solvable at every truncation (step T of `06`, values in `07`). Many-body 2D numbers are Gaussian (Bogoliubov) estimates or two-body predictions. Labels used: **verified** (two independent codes or exact result), **derived** (analytic, checked at low order), **estimate**, **conjecture**, **read only** (from source code, never executed).

Source notes (French PDFs, outside this repo): 3 Dec 2026 "diagnostic et solutions", 5 Dec "compléments théoriques" and "cibles physiques", 8 Dec "Du cylindre au code" (the reference for these files).
