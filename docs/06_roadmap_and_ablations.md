# Roadmap E0–E10 and ablations

Each step has its own exact reference. E1 needs no new code and should come first: if it fails, revisit `02` before writing any 2D code. The file layout is up to you; the 8 Dec note suggested `params`, `twobody`, `terms`, `automaton`, `hamiltonian`, `shifted`, `refine2d`, `observables`, with one test file per step.

| step | goal | exit test |
|---|---|---|
| T | Quadratic toy model on the cylinder (done): chain layout, K_y sectors, Jordan MPO with a W-site cell, VUMPS → expansions → L-BFGS, on a model that is exactly solvable at every truncation (`07`) | MPO equal to three independent constructions to 1e-12 (`wMPS.quad_model` at M = 0, MPSKit's local-operator constructor, product-state formula); tripled cell = 3 × one site; ground state energy, occupations, entropies per bond and P(K_A) against the exact solution at M = 0, 1 |
| E0 | Parameters and conventions: one struct (µ, a, L_y, M, r, wavelet, d_0, d_k, χ, recipe), derived quantities (Δx, k_y list, Λ_x, Λ_y, η, M_max), c supplied by E2, a guard `check_window` | unit tests of conversions; at M = 0 the 1D code receives (µ, c/L_y) |
| E1 | 1D bench of the renormalised coupling, existing wMPS only: optimise `LL_D6_minimal(µ=1, c=c0(r), r)` for r = 2..5, evaluate with `LL_D6`, compare with Bethe; same series at fixed c = 8 | ratio of successive errors ≈ 8 (≈ 2 at fixed c); error ~1e-4 at r = 3 instead of 1.5 % |
| E2 | Two-body calculator (`03`) | tests 1–6 of `03` |
| E3 | Cylinder term list (`05`) | monomial counts, hermiticity, M = 0 = `LL_terms(c/L_y)` |
| E4 | Slice-graded automaton (`05`) | ranks [140, 155, 157] at M = 1; 45 + 128M; residual ≤ 1e-12 |
| E5 | MPSKit integration: `InfiniteMPOHamiltonian` with a W-site cell and heterogeneous physical spaces, K_y sectors, VUMPS | (i) M = 0, one-site cell = `LL_D6_minimal` to 1e-10; (ii) M = 0 with a tripled cell gives the same energy density (normalisation test); (iii) small finite cylinder (few slices, M = 1) = exact diagonalisation of the same H_{r,M} to 1e-10 |
| E6 | Two particles end to end: DMRG on a long finite cylinder, symmetry (N, K_y), sector (2, 0), µ = 0 | = projected two-body ED to 1e-8; ≈ two Lieb–Liniger bosons at c_1D of Result 2 (up to 1/L) |
| E7 | Narrow cylinder, many body: µL_y² ≪ (2π)², e.g. L_y = 1.5ξ; M = 1, 2, 3 with R1′ | Ω per unit length independent of M and equal to Yang–Yang ω(µ, c_1D), up to corrections ~µL_y²/(2π)² ≈ 6 %; without recalibration it drifts with H_M |
| E8 | Shifted basis (optional) | (χ, d) = (1, 1) at α_GP: −µ²/4c to machine precision; c = 0.05–0.2: E/A + µ²/4c → e_fl (`07`) |
| E9 | refine_x and grow_M (`04`), recalibrating at every step | energy conserved by the embeddings (fixed c, before reoptimisation); with R1, optimal energy decreases monotonically in r |
| E10 | Production: loops (a, L_y) → M → r → χ | comparisons C6–C8 |

## Status (12 Dec 2026)
Code in `wMixedBasisMPS` (tests in `test/test_<theme>.jl`, 364 assertions, 10 to 15 min), studies in `notebooks/` (`coupling.ipynb`, `mpo.ipynb`, `cylinder.ipynb`, `production.ipynb`), numbers in `07` under "Measured". Desktop scale only: L_y ≤ 4ξ, M ≤ 3, χ ≤ 64.

| step | status | evidence |
|---|---|---|
| E0 | done | `BoseGas`, `check_window`, `recalibrate`; `test_params.jl` |
| E1 | done for r = 2, 3 (4 at χ ≤ 32); r = 5 not reached | error at c0(r), extrapolated in 1/ξ_χ²: 1.15e-3 (r = 2), 1.5e-4 (r = 3), ratio 7.6; at fixed c = 8: 3.15 %, 1.55 %, 0.79 %, ratios 2.0. `notebooks/coupling.ipynb` §4 |
| E2 | done; exit test 6 reformulated (`03`) | `test_twobody.jl`: tests 1–5 to the digits of `07` |
| E3 | done | `test_terms.jl`: counts, hermiticity, M = 0 ≡ `LL_terms(c/L_y)`, coherent state against the continuum functional |
| E4 | done | `test_automaton.jl`: 45 + 128M for M = 0..4, minimal [155, 157, 140], residual ≤ 1.2e-13 |
| E5 | done | `test_hamiltonian.jl`: (i) 1e-12, (ii) 1e-12, (iii) 1e-12 for M = 0, 1, 2 and N = 2, 3; plus term-by-term evaluation and the twist identity |
| E6 | done | `test_twoparticles.jl`: DMRG = ED to 1e-8; interaction shift = Bethe ansatz at c_1D to 7e-4 (Δx = ξ/2), 9e-5 (ξ/4), 1.2e-5 (ξ/8), independent of M to 1e-5 with R1′ |
| E7 | done for M = 0..2 | Ω per unit length within 1.4e-4 of each other for M = 0, 1, 2 and 8e-4 above Yang–Yang at χ = 32; with the bare coupling of M = 1 kept: 11 % above (M = 0), 3.5 % below (M = 2). `notebooks/cylinder.ipynb` §1 |
| E8 | done (two weak-coupling points, χ ≤ 16) | `test_shifted.jl`: GP identity to 1e-11; Ω/A + µ²/4c = −0.0880 (c = 0.2) and −0.0884 (c = 0.1) against e_fl = −0.0886, with d_0 = 6 and 8, where the unshifted basis at d_0 = 6 fails. `cylinder.ipynb` §5 |
| E9 | grow_M done; refine_x at M = 0 only | `test_transitions.jl`: energy conserved to 1e-11 (grow) and 1e-10 (refine, two-site cell; 1e-13 measured). The path M = 0 → refine_x → grow, recalibrated at each step, works once the new K_y sectors are seeded (`seed_sectors`, `04`); with R1′ there is no monotony in r to test. The M ≥ 1 circuit (SWAP network) is not written |
| E10 | done at desktop scale, one scattering length | grid L_y = 2, 3, 4ξ × M = 0..3 × Δx = ξ/2, ξ/4 × χ = 24, 32, 48 (`production.ipynb`). Retained (M = 2, ξ/4, χ → ∞): Ω/A = −0.1993, −0.1843, −0.1794 (±2e-4), n = 0.3530, 0.3378, 0.3334. Quasi-1D at 2ξ (3e-4 from Yang–Yang); 0.15 % and 0.3 % from Mora–Castin plus the finite-size term at 3 and 4ξ (C6, C8 at that level; C7 by 2.4 % in E/N, finite L_y). Not reached: laws of convergence in M and Δx, L_y ≥ 6ξ, χ ≥ 100 at M ≥ 3, other a: compute node |

Ablations run: A1 (the three recipes, `cylinder.ipynb` §2), A5 (shifted basis), A6 (d_0, d_k), A7 (K_y against no symmetry, one point), A10 (climb against direct, one point). Not run: A2, A3, A4, A8, A9, A11–A13.

What changed with respect to the plan: the MPO levels given to MPSKit are the slice grades (`05`); R1′ is the default recipe of `BoseGas`; the certificate of the MPO is relative to the largest coefficient of the same degree; `refine_x` returns by default a state with one site per cell, which is a projection (`04`).

Step T is not on the critical path of the physics (no contact, no coupling to calibrate): it de-risks E5 before any quartic term exists. It leaves E5 with the quartic MPO only: tests (i) and (ii) of E5 have their quadratic analogues in `wMixedBasisMPS/test/test_mpo.jl`, and `jordan_mpo` is the builder E4 will feed.

## Pitfalls worth knowing in advance
- **E1:** the paper's χ = 16 entanglement error (~3e-4) is above the expected error at r = 3 (~1e-4). Push χ and the boson cutoff until that error is ≪ 1e-5, and check it with a χ series. With c0 < c the energy is no longer a bound for H at c, so the error can turn negative: look at |error| and at ratios. Use the exact c0 values; the Bethe reference must be good to ≥ 1e-8.
- **E6:** the box must be long compared with 1/c_1D. Energies are small, so work in relative precision. Handle boundaries as the finite-chain models of wMPS do.
- **E7:** compare at fixed µ. The correction 1/(2c_1D(κ)) ≈ 1/(2c_1D) − ζ(3)κ²L_y³/(32π³) captures part of the finite-energy effect. L_y = ξ gives a tighter test but needs finer r.
- **E10:** the observables are Ω/A, n = Σ_k⟨a†a⟩/(L_yΔx), occupation per k (depletion), |⟨a_{n,0}⟩|²/(L_yΔx), entropy at every bond, ξ_χ, and g1(x) of the k = 0 mode. Extrapolate in the order χ, then r (in Δx for R1, Δx³ for R1′; the two bracket the result), then M (1/M² and 1/M terms), then L_y (L_y^{-3}). Separating mean field from corrections needs ~1 % relative precision.

## Budget
| tier | content | cost |
|---|---|---|
| 1 | E1, E2 and their tests | hours, no 2D |
| 2 | E3–E7; ablations A1, A4, A6–A9 at L_y ≤ 4ξ, M ≤ 2; C1–C3 | days, laptop |
| 3 | E8–E10; remaining ablations; C4–C8 | weeks, compute node for M ≥ 3, χ ≥ 400 |

## Reference configuration (for ablations)
µ = 1, a = 0.0173ξ (na² ≈ 1e-4); L_y = 4ξ, M = 2 (fast), then L_y = 8ξ, M = 4; D6, Δx = ξ/4 (r = 2); R1′ at κ → 0; slice-graded certified MPO; unshifted Fock, d_0 = 8, d_k = 4; K_y only, real tensors, order (0, +1, −1, …); VUMPS then L-BFGS; χ ∈ {64, 128, 256} plus extrapolation.

## Ablations (change one ingredient; a contradiction with "expected" signals a bug)
| | change | expected |
|---|---|---|
| A1 | calibration: fixed c / R1 / first order / R1′ | fixed c: no limit, −0.028µ² per doubling of the cutoffs, dependence on H_M; R1: monotone O(Δx); R1′: fast plateau. This is the key figure of the project (Ω/A vs log2 Λ). |
| A2 | matching energy κ → 0 / κ² = µ | ~2e-3 difference at ξ/4 |
| A3 | D6 / D8 | R1: error ratio ≈ 0.75; R1′: D8 clearly better; MPO 62 + 192M |
| A4 | MPO: slice-graded / merged minimal / site-graded / range 3 / localised | identical energy for the exact ones; site grading ∝ M² |
| A5 | k = 0: Fock / shifted with frozen α / shifted recentred | no gain at the reference point; at c = 0.1, d_0 drops from 30–120 to 9–19 |
| A6 | d_0 ∈ {4, 6, 8, 12}, d_k ∈ {2, 3, 4, 6} | fast convergence; d_k = 3 to 6 suffices |
| A7 | symmetry: none / K_y / (N, K_y) | largest K_y block 10–20× smaller than χ; (N, K_y) costs +½ ln K of entropy |
| A8 | mode order: (0, +1, −1, …) / (−M..M) / merged pairs | splitting a pair costs ≤ 0.1; max D_MPO 421 vs 405 at M = 3 |
| A9 | real / complex tensors | same energy, complex slower |
| A10 | path: direct / x then M / M then x / without intermediate recalibration | x first at small M is cheapest; skipping recalibration gives false plateaus |
| A11 | VUMPS / VUMPS + L-BFGS / IDMRG2 | L-BFGS for the end of convergence, as in 1D |
| A12 | contact (R1′) / Gaussian potential at the same a | < 1 % up to na² ~ 1e-3; expensive |
| A13 | budget on M (Λ_y) vs r (Λ_x); sharp vs smooth k_y cutoff | convergence in M in 1/M² and 1/M |

## External comparisons
C1 Lieb–Liniger (E1, E7) · C2 exact two-body problem (E2, E6) · C3 ED of a small finite cylinder (E5) · C4 Gross–Pitaevskii identity (E8) · C5 projected Bogoliubov e_fl (E8) · C6 Mora–Castin equation of state · C7 diffusion Monte Carlo (Pilati et al.) · C8 L_y^{-3} finite-size law · C9 performance (Motruk et al.: ×20 in time, ÷6 in memory with K_y; 1D minimal MPO ~9× faster).
