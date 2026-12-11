# Open points

## Decisions pending with the supervisor (A. Tilloy)
1. The target na² (or ln(L_y/a)): this, not c, defines the model.
2. R1 or R1′ as the main mode. Recommendation: run both, since their gap measures the scale error.
3. The U(1)-broken, K_y-conserving ansatz as the default.
4. The objective beyond the homogeneous ground state. Candidates, in order of unique value per cost:
   - excitations and dynamics resolved in K_y (`QuasiparticleAnsatz`, sector argument; no change to the MPO);
   - K_y-resolved entanglement spectrum;
   - bosonic quantum Hall in Landau gauge (changes the ansatz: N conserved, sliding k window).

   The choice fixes which design hooks in `05` matter.

## Inconsistencies between the source notes
- **Where to match T.** The 5 Dec note recommends E = −2µ as the production default, with a first production point at Δx = ξ/2, L_y = 8ξ plus finite-size subtraction. The 8 Dec roadmap keeps κ → 0 and Δx = ξ/4, and makes κ² = µ ablation A2. These files follow 8 Dec; keep κ* as a parameter.
- c_8 at na² = 1e-4, L_y = 8ξ: 3.97 (3 Dec) vs 3.98 (8 Dec, recomputed).
- MPSKit version: the notes read v0.14.1, while wMPS pins 0.13 (`dense-blas`).

## Never executed or conjectural
- No MPS of the interacting 2D gas has been run. The only 2D MPS runs are those of the quadratic toy model (step T, gapped): they confirm the Gaussian entropies of the gapped modes at L_y = 4, M ≤ 2, nothing about the gapless phase mode. All other entanglement and χ estimates are Gaussian.
- Compatibility of the slice-graded automaton with MPSKit's triangular `JordanMPOTensor` structure: executed for the quadratic toy model (multi-site cell, pass-through identities, K_y charges), read only for the quartic automaton.
- The Δx³ error of R1′: verified by ED at N = 2, 3 only; the thermodynamic limit is a conjecture.
- c_1D = 2π/(L_y ln(L_y/2πa)): derived two ways and verified to 1e-4, but not found in the literature.
- The gain of κ² = µ matching beyond Bogoliubov is an estimate (factor ~5–10, not the 40–80 seen at Gaussian level).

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
- The wPEPS track (D6⊗D6 iPEPS with an on-site "localised" regulator): a separate exploration, not part of this code.

## Discarded (no need to revisit)
- Wavelets in both directions with a snake MPS: MPO rank doubles and K_y is lost.
- Fixed c at balanced cutoffs.
- Coiflets; diagonal gausslets (except as the localised-regulator ablation).
- Gaussian smoothing in k_y; effective-range operators; Lee–Suzuki or transcorrelated Hamiltonians.
- O(2) symmetry (`CU1Irrep`) by merging k and −k; splitting the k = 0 site; GPU for now.
