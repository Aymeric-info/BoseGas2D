# Benchmarks with a fixed Hamiltonian

Idea of 14 Dec 2026, not yet discussed with the supervisor. The contact gas set by a stays the target (`02`). These benchmarks are additions: they test `wMixedBasisMPS` on a Hamiltonian that does not change from one truncation to the next. There, energies are strict upper bounds and decrease monotonically, which R1′ cannot offer across resolutions (`02`, recipe table).

## Why the target gives no bound across truncations
R1′ recomputes c for each (r, M, L_y). Each energy bounds its own H_{r,M}(c_r) and nothing else. Since c_r < c_M(a) and c_r → c_M(a) as r → ∞, at every r we have E^{R1′}_r ≤ E^{R1}_r (**derived**: the projected interaction is positive, so the energy increases with c). E^{R1′}_r may still lie below the continuum value E[H_M(c_M)]. The checks that remain are convergence to a plateau that does not depend on the regulator, plus the references of `07` (Yang–Yang on the narrow cylinder, Mora–Castin with the ΔFS term and DMC on wider ones).

## B1: contact at fixed (M, c), refinement in x
At fixed M and continuous x, H_M(c) is a well-defined 1D gas with 2M + 1 components (`02`). With the recipe `:fixed`, every H_{r,M} is a Galerkin projection of this one operator. Energies are then strict upper bounds that decrease monotonically in r, and the limit r → ∞ exists. This is R1 when c = c_M(a).

- Cost: no new code. Optimise at ξ/2, then use `refine_x` and L-BFGS alone (`04`, `08`) to reach r = 3 and 4 at M = 1 and 2 on the desktop.
- What it tests: the Galerkin projection, `refine_x`, the optimiser, the K_y sectors and the extrapolation in χ, all against a true bound.
- Limits:
  - The error is O(Δx) at fixed c (`02`, Result 2), so the convergence is slow and needs a Richardson extrapolation.
  - At M ≥ 1, H_M has no known exact solution: the pair terms such as (0, 0) → (+1, −1) make it a priori non-integrable (**conjecture**). An exact value needs a second code: ED with two or three bosons, or a finite DMRG on a fine grid.
  - It does not test M: at fixed c, the sequence in M has no limit (`02`).
- Choice of (M, L_y): keep Λ_y = 2π(M + ½)/L_y fixed. Since H_M ≈ ln(M + ½) + γ, at Δx → 0 the scattering length is a ≈ e^{−γ−2π/c}/Λ_y (**derived**). A fixed c at fixed Λ_y is therefore a fixed a, up to O(1/M²). The R1 couplings of `07` ("Realistic sizing", M = L_y/2ξ) tend to a constant as L_y grows.

## B2: Gaussian potential (ablation A12)
V(r) = V_0 e^{−r²/2σ²} gives a well-defined 2D Hamiltonian with no renormalisation. The spaces are nested both in r (Daubechies) and in M (plane waves), so energies are strict upper bounds, monotone in r and in M (**derived**, to be checked in the code). Modes with |k_y| ≫ 1/σ barely couple. With σ ~ ξ/2 at L_y = 2ξ, M = 2 to 3 should be enough on the desktop (**estimate**).

- What it tests: convergence in M of a fixed Hamiltonian, the only test of M that the contact cannot provide. As A12, it also measures the universality of the contact: same a, from ln(σ/a) in `07`.
- Cost: weeks of work.
  - The MPO changes: the potential couples slices up to a few σ/Δx apart. That needs a new automaton, whose rank grows with σ/Δx, and a new certificate (`05`).
  - Exact references are needed first: the two-body problem on the cylinder (ED), and Bogoliubov at weak V_0, which becomes exact for a soft potential at high density (`07`).
- Limit: for σ ~ ξ the physics is not universal. Universality returns only for σ ≪ ξ, where the cost comes back.

## Common caveat
Neither benchmark removes the main limit of the desktop runs, which is χ: the gapless phase mode, χ ∝ e^{0.22 L_y/ξ} (`04`) and the sector traps (`08`). B2 helps with the convergence in M, not with the cost in χ. Together with the quadratic toy model (step T of `06`, exact at every truncation), B1 already covers the machinery. B2 is worth its cost only if a demonstration in M is wanted.
