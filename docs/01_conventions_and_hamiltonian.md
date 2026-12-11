# Conventions and Hamiltonian

Single source of truth: no constant should be defined in two places in the code.

## Units
ħ = 2m = 1. µ = 1, so ξ = 1/√µ = 1 is the length unit. Δx = 2^-r. Wavelet D6 unless stated. γ = 0.5772 (Euler), H_M = Σ_{j=1}^{M} 1/j.

**Contact convention (must):** c ψ†ψ†ψψ corresponds to the two-body potential 2c δ, and the T-matrix equals 2c at Born order. Mixing this with a g = 2c convention shifts the whole calibration.

## Cylinder and mixed basis
ψ(x, y) = Σ_n Σ_{|k|≤M} s^r_n(x) e_k(y) a_{n,k},  e_k(y) = e^{2iπky/L_y}/√L_y,  k_y = 2πk/L_y.

Continuum Hamiltonian: H = ∫ d²x [∇ψ†·∇ψ + c ψ†ψ†ψψ − µ ψ†ψ].

Code convention H_code = 2^r H (as in wMPS), so that the energy per slice is a density per unit length of cylinder:

H_code = 2^{3r} Σ_{n,m,k} K_{m−n} a†_{n,k} a_{m,k} + 2^r Σ_{n,k} (k_y² − µ) a†_{n,k} a_{n,k}
       + (2^{2r} c / L_y) Σ_n Σ_{α,β,δ} Γ4_{αβδ} Σ_{k1+k2=k3+k4} a†_{n,k1} a†_{n+α,k2} a_{n+β,k3} a_{n+δ,k4}

- x-hopping conserves k; transverse energy k_y² is diagonal; the interaction conserves transverse momentum and carries 1/L_y.
- The two most likely bugs: the 1/L_y of the interaction and the 1/√L_y normalisation of e_k.
- Energy: (energy per slice of H_code) / L_y = Ω/A.
- Cutoffs: Λ_x = π/Δx, Λ_y = 2π(M + ½)/L_y, η = (2M+1)Δx/L_y = Λ_y/Λ_x.
- Truncations: r, M, local dimensions d_k, bond dimension χ. L_y is physical and is extrapolated.

## Rules
- **Momentum conservation without modulo:** k1 + k2 = k3 + k4 with all |k_i| ≤ M. Plane waves are not a lattice in k; an umklapp term would be a term that does not exist.
- Γ4 is fully symmetric: sum over all offsets, as `LL_terms` does, and the k combinatorics follows.
- Several operators on the same site (n, k) combine into the normal-ordered (a†)^p a^q, built from truncated matrices as `boson_alphabet` does. Only normal order is exact on the truncated space.
- All matrix elements are real: use Float64.

## Coefficients (D6)
- K = (K0..K4) = (295/56, −356/105, 92/105, −4/35, −3/560), K_{−s} = K_s (`wMPS.K6`). Σ_a K_a = 0. ε(q) = K0 + 2 Σ_s K_s cos(sq) = q² + 0.146 q⁶ + O(q⁸) ≥ q².
- Γ4: `wMPS/data/gamma4_D6_save_arr.h5` (9×9×9, 369 nonzero, Γ4_000 = 0.952854, partition of unity Σ Γ4 = 1).
- The wMPS constructors default to µ = 2.0, c = 1.0: always pass µ and c explicitly.

## First structural test
At M = 0, H_code is exactly `LL_D6` / `LL_D6_minimal` with (µ, c → c/L_y).
