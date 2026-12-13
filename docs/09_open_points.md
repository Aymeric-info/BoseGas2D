# Open points

## Decisions pending with the supervisor (A. Tilloy)
1. The target na² (or ln(L_y/a)): this, not c, defines the model.
2. R1 or R1′ as the main mode. Recommendation: run both, since their gap measures the scale error. Measured since (`07`, "Measured"): at L_y = 2ξ and Δx = ξ/2 to ξ/4 the gap is 7 to 18 % of Ω, almost all of it the O(Δx) error of R1, while R1′ moves by 1e-4 between the same truncations. The code takes R1′ as the default of `BoseGas`; R1 remains the strict bound.
3. The U(1)-broken, K_y-conserving ansatz as the default. Measured since: at L_y = 2ξ, M = 1 the K_y symmetry brings no gain yet (a dense MPS of χ = 16 has the energy of a K_y one of χ ≈ 22 for a similar time); its interest has to be re-measured at L_y ≥ 8ξ.
4. The objective beyond the homogeneous ground state. Candidates, in order of unique value per cost:
   - excitations and dynamics resolved in K_y (`QuasiparticleAnsatz`, sector argument; no change to the MPO);
   - K_y-resolved entanglement spectrum;
   - bosonic quantum Hall in Landau gauge (changes the ansatz: N conserved, sliding k window).

   The choice fixes which design hooks in `05` matter.

## Inconsistencies between the source notes
- **Where to match T.** The 5 Dec note recommends E = −2µ as the production default, with a first production point at Δx = ξ/2, L_y = 8ξ plus finite-size subtraction. The 8 Dec roadmap keeps κ → 0 and Δx = ξ/4, and makes κ² = µ ablation A2. These files follow 8 Dec; keep κ* as a parameter.
- c_8 at na² = 1e-4, L_y = 8ξ: 3.97 (3 Dec) vs 3.98 (8 Dec, recomputed).
- MPSKit version: the notes read v0.14.1, while wMPS pins 0.13 (`dense-blas`).
- Exit test 6 of `03` ("1e-4 as soon as L_y ≥ 8Δx") does not hold as written: the mismatch between the plane and the cylinder is set by M (2e-4 at M = 4, 6e-5 at M = 8). `03` is corrected; nothing downstream used it.
- `05` counted 46 444 monomials at M = 4 for the certificate; the code finds 46 462 distinct operator strings (180 522 monomials before merging). The difference, 18 = 2W, is unexplained and harmless.
- M_max: `02` and `07` use M_max ≈ 0.09 L_y/a = e^{−γ}L_y/2πa, while the pole of c_M(a) is at H_M = ln(L_y/2πa), i.e. M + ½ ≈ M_max. `check_window` tests the exact condition.

## Never executed or conjectural
- MPS of the interacting 2D gas have now been run, at laptop scale only: L_y ≤ 4ξ, M ≤ 2, χ ≤ 64, Δx ≥ ξ/4 (`notebooks/cylinder.ipynb`, `runs/cylinder/runs.jsonl`). Everything about wider cylinders is still Gaussian: the entanglement budget of `04`, the χ needed at L_y ≥ 8ξ, the gain of the K_y blocks. What the runs do show: the entropy of a cut is 0.11 + (1/6) ln ξ_χ for all L_y ≤ 4ξ (the phase mode; the area-law term is not resolved), and at fixed χ the correlation length reached drops from 53ξ (M = 0) to 9ξ (M = 1, 2) at L_y = 1.5ξ.
- Compatibility of the slice-graded automaton with MPSKit's triangular `JordanMPOTensor` structure: executed (`05`, `08`).
- The Δx³ error of R1′: **verified** at the two-body level on the cylinder (ED against the Bethe ansatz: 5.8e-3, 7e-4, 9e-5, 1.2e-5 for r = 0..3, for M = 0 and 1), and consistent with the many-body 1D bench (1.15e-3 and 1.5e-4 at r = 2 and 3, ratio 7.6, one ratio only). Beyond that it is still a conjecture, in particular for the 2D many-body problem, where a three-body term induced by the regulator would show up.
- c_1D = 2π/(L_y ln(L_y/2πa)): derived two ways and verified to 1e-4, but not found in the literature. Now also **verified** on energies by calculations that do not use it: two bosons in a long cylinder against the Bethe ansatz (to 1e-5 at Δx = ξ/8), and the many-body grand potential of a narrow cylinder against Yang–Yang (to 8e-4 at Δx = ξ/4, χ = 32, M = 0, 1, 2).
- The production grid (`07` "Measured") is limited by the bond dimension: ±2e-4 on Ω/A at M = 2, χ = 48, not controlled at M = 3, χ = 32. The convergence laws in M (1/M², 1/M) and in Δx (Δx³ with R1′) for the 2D many-body problem, and the L_y^{-3} law, are not established by it: differences between neighbouring truncations are of the size of that error bar.
- From M = 0 to M = 1 the energy leaves the quasi-1D value by +1.5e-3 at L_y = 3ξ and +3.9e-3 at 4ξ although the coupling is matched at zero energy for both: the formula c_1D = 2π/(L_y ln(L_y/2πa)) describes the gas only for µL_y² ≪ (2π)², as `02` says; at 4ξ (µL_y²/4π² = 0.41) the first transverse channel is open physics. This is expected, and it is the first place where the 2D gas shows in the data.
- `refine_x` now works at any M (`04`). Still not written: a refinement that keeps one slice per cell without projecting (the projection starts 0.7 to 1.6 % above the optimum), and the circuit for D8.
- **The K_y sectors of the bonds are part of the error bar.** VUMPS and L-BFGS do not move states between sectors (`08`, "Sectors"). The worst case (5e-3 at M = 1, χ = 24) is repaired by a cut on Schmidt values or a few sweeps of IDMRG2, but at M = 2, χ = 24 four ways to the same bond dimension still differ by 3e-4, the best being a random start with a wide range of sectors, three times slower. Nothing guarantees that the χ = 32 and 48 states of the production grid have the best distribution; its ±2e-4 should be read with this in mind. A procedure that settles the sectors at M ≥ 2 (more IDMRG2 sweeps, a symmetrised cut) is to be found.
- **Resolution error of the many-body gas.** At L_y = 2ξ, M = 1, R1′, Ω/A goes down by 1.4e-4 from ξ/2 to ξ/4 and 0.9e-4 from ξ/4 to ξ/8 at every χ ≤ 48 (`07`): not the Δx³ of the two-body problem. On the narrow cylinder at M = 0 the error against Yang–Yang falls by 3.6 per level for D6 and 6.3 for D8, and D8 gains a factor 1.5 to 2.7 where the two-body error gains 5. Part of the many-body error is therefore not the two-body contact error; what it is (finite-energy dependence of the lattice T-matrix, a three-body term of the regulator) is not identified. The 1D bench E1 at c = 8 had given a ratio 7.6 between r = 2 and 3.
- **Finite-energy effects of the closed channels.** With M ≥ 1 the two-boson shift differs from the M = 0 one by −1.1e-4 (ξ/2) to −1.9e-4 (ξ/4), the same for D6 and D8, and matching at κ² = µ moves the many-body Ω/A by 6.4e-4 at L_y = 2ξ. Zero-energy matching leaves an error of that size at small M; whether κ² = µ reduces the dependence on M has not been tested (A2 was run at one M).
- After `grow_modes` the optimisation is trapped in the sector without the new modes unless the bonds are seeded (`04`, `seed_sectors`). The milder form of the same trap, a sector present but with too few states, is the point above.
- The optimisation is path dependent at the 1e-5 level at χ = 24 (two expansion schedules give Ω/A differing by 2.5e-5 at L_y = 2ξ, M = 1), well inside the entanglement error but above the Fock error (6e-7 at d_0 = 5, d_k = 3).
- The gain of κ² = µ matching beyond Bogoliubov is an estimate (factor ~5–10, not the 40–80 seen at Gaussian level).

## The wPEPS track
The package `wPEPS` (D6⊗D6 iPEPS on the plane, on-site "localised" regulator) now exists, from the design note `PEPS ondelettes gaz de Bose 2D.md` (outside the repo, not part of `docs/`). Its physics layer (two-body calibration, H_r and H2, exact references, ED on a torus) is tested against exact values; its PEPS layer finds ground states at D = 2 (`wPEPS/README.md`, runs `wPEPS-E2` of the ledger). What the implementation found against the design note:
- **The best product state is not Gross–Pitaevskii** (**verified**: closed form, brute-force minimisation and the D = 1 optimiser). On-site squeezing renormalises c to c/(1 + c/2K₀), and the energy lies below −µ²/4c by µ²/8K₀ = 0.0237µ² whatever c. The note's "D = 1 gives GP" holds for coherent states only; the D = 1 reference is `product_minimum`.
- **A real tensor with PEPSKit's C4v symmetry cannot describe a condensate** (**derived**, and **verified** numerically on random states and on hard-core bosons). Such a state is reflection positive: ⟨X₀X₁⟩ ≥ 0 and ⟨P₀P₁⟩ ≤ 0 for X = a + a⁺, P = i(a⁺ − a), so hard-core bosons at µ = 0 stay at the mean-field energy −1 at every D, and H2 and the gas are out of reach. The note's ansatz (real, `RotateReflect`, `C4vCTMRG`) is therefore replaced by a C4v symmetry acting with signs (+1, −1, +1, …) on the virtual indices, equivalent to a complex tensor symmetric under reflections; `C4vCTMRG` no longer applies.
- **D8 two-body constant**: C(∞) = −0.824819 for the Galerkin regulator, not −0.646436: the Python oracle `twobody_2d.py` cuts a direction of the Gram matrix of eigenvalue 3e-13 (**verified** by a κ² extrapolation; the D6 values are unaffected).
- Minor: `ir_gap_energy_out.txt` at ξ_D = 50 (1.469e-7, not 1.486e-7); the Mora–Castin lattice paper is arXiv:0901.2943; the note's statement that QR-CTMRG needs C4v is outdated (arXiv:2607.15158).

Open on this track:
- **The gradient of the twisted states.** PEPSKit's reverse-mode gradient through the generic CTMRG does not finish compiling on the desktop, so the optimisation uses finite differences over the invariant coordinates: minutes at D = 2, about 10 s per gradient at D = 3 for d = 2. A C4v CTMRG for the signed symmetry (corner symmetric for an indefinite metric) with the fixed-point gradient is the missing piece for D ≥ 3; whether to write it is to be decided.
- First numbers (**estimate**, D = 2, χ = 8): hard-core bosons e = −1.095317 (Monte Carlo −1.097648), |⟨a⟩|² = 0.2056, stable to 4e-8 up to χ = 32; H2 at Δ = ξ/2, d = 4: e = −0.06774 against the exact −0.069069 (97 % of the correlation energy), ξ_D ≈ 2.9 sites, not converged in 200 steps and moving by −1.0e-4 from χ = 8 to 16. The law δe ≈ 0.019 µ²(ξ/ξ_D)³ cannot be tested at such short ξ_D.
- A generic CTMRG started from a random real environment can stall or converge to an environment that describes nothing (H2 optimum at χ = 8: energies from −0.62 to +0.02 with a convergence error of 1e-10); `environment` therefore starts from the identity between the two layers, which gave the right value in every case tried. The twisted family also contains non-injective states where a real environment gives unphysical numbers without failing (reported by `imbalance`, not rejected during the line search); the correlation length is not converged in χ at χ ≤ 32; several minima lie within 3e-5 for hard-core bosons; the signature of the bond signs is a free choice from D = 4 on.
- The Galerkin regulator exists in the two-body calculator only; steps É3 (interacting gas) to É6 of the note have not been run.

## To report upstream
- `InfiniteMPOHamiltonian(Ws::Vector{<:Matrix})` in the `dense-blas` fork fails for multi-site cells (`08`, "Executed on the toy model"). We work around it in `wMixedBasisMPS.jordan_mpo`; the fix in the fork is one line (skip a number entry while both of its levels are unknown).

## Missing material
The prototypes cited by the notes (`twobody.py`, `automaton.py`, `mpo_rank.py`, `scripts_etude_2/`) are not available. Python oracles from the later wPEPS study (`wavelets.py`, `twobody_2d.py`, `coeffs_D6.npz`) may be supplied; otherwise the values in `07` suffice.

## Deferred (do not implement unless asked)
- Pair-momentum coupling c_Q = 2π/[ln(L_y/2πa) − ψ(M + 1 − |Q|/2) − γ] fixes the Galilean defect exactly at two-body level, but costs +24M² in MPO rank. It only matters with currents, solitons or gauge fields.
- Moving-condensate test (shifted k window): Galilean defect ≈ 5.4 % of |Ω| at (8ξ, M = 4, one unit of momentum).
- Tan contact C/A = c²⟨ψ†²ψ²⟩ = 2π ∂(Ω/A)/∂ln a, the anomalous pressure relation, subtraction of the Bogoliubov finite-size term, and Luttinger K from g1.
- The three-body term induced by the regulator (ED protocol at N = 3); the two-site variance for uniform MPS.
- B-splines instead of D6 (β = 0.108 vs 0.174, a 1.6× gain on the contact error): off-topic, since the project is about wavelets.

## Discarded (no need to revisit)
- Wavelets in both directions with a snake MPS: MPO rank doubles and K_y is lost.
- Fixed c at balanced cutoffs.
- Coiflets; diagonal gausslets (except as the localised-regulator ablation).
- Gaussian smoothing in k_y; effective-range operators; Lee–Suzuki or transcorrelated Hamiltonians.
- O(2) symmetry (`CU1Irrep`) by merging k and −k; splitting the k = 0 site; GPU for now.
