# Two-body calculator (step E2)

Provide c_1D(c; r, M, L_y) and its inverse `calibrate(a; r, M, L_y, recipe)` for R1, first order and R1′. Julia is the natural choice, since calibration is called inside the r/M loops. Cache the result: c depends only on (a, r, M, L_y, wavelet, recipe[, κ*]).

Implemented in `wMixedBasisMPS/src/twobody.jl` (`coupling_1d`, `calibrate`, `lieb_liniger_coupling`, `plane_constant`); the exit tests below are `test/test_twobody.jl`. The formulas of this note survived the tests unchanged, except exit test 6.

## Projected T-matrix (derived; verified by two codes)
At finite r the projected interaction is no longer a contact, but its T-matrix is exact: with D the restriction to the diagonal Ψ ↦ Ψ(x, x), V = 2c D†D and T(E) = D† [1/(2c) − D G0(E) D†]^{-1} D. At zero total momentum it reduces to a 5×5 problem (units Δx = 1):

- φ_α(x) = Σ_m s(x−m) s(x−m−α), α = 0..4
- g(j) = ∫_{−π}^{π} dq/2π cos(qj) (1/L_y) Σ_{|k|≤M} 1 / (E − 2ε(q) − 2k_y²)
- G′_00 = g(0), G′_0β = 2g(β), G′_αβ = 2g(α−β) + 2g(α+β)
- S_αβ = Σ_n Γ4_{α,n,n+β} (rank 4), u = (1, 2, 2, 2, 2)
- T_low(E) = e_0ᵀ [ (1/2c) 1 − G′S ]^{-1} u
- The code uses the unfolded form, α, β ∈ −4..4 and u = 1. Since 1ᵀS = e_0ᵀ (partition of unity), the infrared part of g, the same for all (α, β), drops out exactly: g = d(κ) 11ᵀ + ĝ gives 1/T_low = 1/t̂ − d(κ) with t̂ = e_0ᵀ[(1/2c) − ĝS]^{-1} 1 finite at κ = 0, and on the cylinder 1/(2c_1D) = L_y/t̂ with no extrapolation in κ. On the image of S = QΛQᵀ, t̂ = ωᵀ[(1/2c) − B]^{-1}ω with ω = Λ^{1/2}Qᵀ1 and B = Λ^{1/2}QᵀĝQΛ^{1/2}, regular at c → ∞ (**derived**, checked by all the tests below).
- Extraction at E = −2κ² → 0⁻: in 1D, 1/T_low = 1/(2c_eff) + 1/(4κ); on the cylinder, 1/(2c_1D) = L_y/T_low − 1/(4κ).
- First order: 1/T_low ≈ 1/(2c) − g(0), whose expansion gives β_N = 1/π² + (1/π) ∫_0^π dq [1/q² − 1/ε(q)].

Re-derive anything that fails the tests below: the formulas come from a note, not from running code.

## Numerical traps
- **S has rank 4** (because Σ_α α² φ_α ≡ 0; eigenvalues 1.155, 0.103, 5.47e-4 and 1.18e-7 for D6). Work in its image, otherwise the c → ∞ limit is unstable. The smallest eigenvalue makes the approach to the pole extremely slow: on the balanced plane a/Δx = 0.79 at c = 1e7, 0.94 at c = ∞.
- **Catastrophic cancellation:** ε(q) − q² = O(q⁶). Evaluate 1/q² − 1/ε(q) by a Taylor series below some q*. This bug once biased D8 predictions by 1 %.
- **The k = 0 channel diverges as 1/(4κ).** Subtract it analytically. Its integrand peaks at q ~ κΔx: use adaptive quadrature with a breakpoint, or subtract the parabolic Lorentzian analytically. Extrapolate in κ² over several κ.
- **Units:** the factor 4^r in front of ε, k_y = 2πk/L_y, and the average (1/L_y)Σ_k inside g(j).
- **Root finding:** solve in u = 1/c, which is nearly affine, with bracketing. If the target needs u ≤ 0 you are beyond the pole: raise an explicit error, never return a value silently.

## Exit tests
1. Square lattice, parabolic dispersion, on-site coupling: Mora–Castin constant K2 = e^{−γ+2G/π}/π = 0.320195 (G = Catalan), to 6 digits.
2. First order: β6 = 0.1738, β8 = 0.1298.
3. Δx → 0 reproduces Result 1 of `02`.
4. M = 0, µ = 1, c = 8: c0(r) = 5.90, 6.80, 7.36, 7.67 for r = 2..5. The closed form 1/c0 = 1/c + β6Δx agrees to better than 1 %.
5. Balanced plane (η = 1): C_1(c → 0) = 0.948 (full C_η table in `07`).
6. Cylinder: the formula c_1D = 2π/(L_y ln(L_y/2πa)), with a taken from C_η at the same cutoff Λ_y = 2π(M + ½)/L_y, matches up to the remainder of the sum over k_y, H_M − ln(M + ½) − γ ≈ 1/(24(M + ½)²), divided by ln(L_y/2πa) and reduced by 15–25 % by the wavelet dispersion at the edge of the band: 2e-4 to 5e-4 at M = 4, 6e-5 to 1.3e-4 at M = 8. The earlier wording, "1e-4 as soon as L_y ≥ 8Δx", does not hold: the mismatch is set by M, not by L_y/Δx (2e-3 at L_y = 8Δx, M = 1). It does not enter the calibration, which uses the cylinder formula directly.

## Optional hooks
- Evaluate at finite pair energy E = −2κ*² (κ*² = µ option, see `02`).
- Nonzero total transverse momentum Q, if c_Q is ever needed.

## Oracles
The original cylinder prototype (`twobody.py`) is not available. Python scripts from a later study may be supplied alongside these notes: `wavelets.py` (filter, K, Γ4 by refinement), `twobody_2d.py` (its case (c) is the mixed basis on the infinite plane, which reproduces the C_η table, and its case (d) is the Mora–Castin square lattice). If they are absent, the numbers above are enough.
