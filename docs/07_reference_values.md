# Reference values

Units ħ = 2m = 1, µ = 1 (ξ = 1) unless stated.

## Lieb–Liniger (Bethe / Yang–Yang, grand canonical), H = ∫ ∂ψ†∂ψ + c ψ†ψ†ψψ − µψ†ψ
| µ | c | n | ω = ⟨H⟩/L |
|---|---|---|---|
| 1 | 1 | 0.7419579 | −0.4157812 |
| 1 | 8 | 0.3559945 | −0.2306614 |
| 1 | 200 | 0.3196671 | −0.2128846 |

```python
import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.optimize import brentq
def lieb_liniger(mu, c, n_nodes=600):
    """Yang-Yang at T=0: returns density n and <H>/L."""
    x, w = leggauss(n_nodes)
    def solve(q):
        k, wk = q * x, q * w
        ker = 2 * c / (c**2 + (k[:, None] - k[None, :])**2) * wk[None, :] / (2 * np.pi)
        A = np.eye(len(k)) - ker
        return k, wk, np.linalg.solve(A, k**2 - mu), np.linalg.solve(A, np.full(len(k), 1 / (2 * np.pi)))
    def eps_edge(q):
        k, wk, eps, _ = solve(q)
        return q**2 - mu + np.sum(2 * c / (c**2 + (q - k)**2) * wk * eps) / (2 * np.pi)
    q = brentq(eps_edge, 1e-3, 10 * np.sqrt(mu) + 10)
    k, wk, eps, rho = solve(q)
    return np.sum(wk * rho), np.sum(wk * eps) / (2 * np.pi)
# lieb_liniger(1.0, 8.0) -> (0.3559945, -0.2306614)
```

## 1D paper error explained (µ = 1, c = 8): relative error on ω at fixed c, two-body prediction (%)
| r | 1 | 2 | 3 | 4 | 5 | 6 | 8 |
|---|---|---|---|---|---|---|---|
| D6 | 6.07 | 3.04 | 1.51 | 0.756 | 0.377 | 0.189 | 0.047 |
| D8 | 4.44 | 2.24 | 1.12 | 0.562 | 0.281 | 0.141 | 0.035 |

## Improved 1D coupling c0(r) (µ = 1, target c = 8, D6)
| r | 2 | 3 | 4 | 5 |
|---|---|---|---|---|
| c0, exact T-matrix | 5.90 | 6.80 | 7.36 | 7.67 |
| c0, closed form 1/c0 = 1/c + β6Δx | 5.94 | 6.82 | 7.36 | 7.67 |
| expected error | ~8e-4 | ~1e-4 | ~1e-5 | ~2e-6 |

## Constants
β6 = 0.17381, β8 = 0.1298, β10 = 0.117, β∞ = 1/π² = 0.1013 · ρ6 = 0.062, ρ8 = 0.011 (1/T = 1/(2c_eff) + 1/(4κ) + ρκ²Δx³) · ρ2 = 0.013 (2D energy dependence C(κ) = C + 4πρ2κ²Δx², η = 1) · K2 = 0.320195 · pole Λa = 2e^{−γ} ≈ 1.12 (disc), Λ_y a = e^{−γ} ≈ 0.56 (cylinder) · ln2/8π = 0.0276 · Γ4_000 = 0.952854.

## Balanced plane: ln(Δx/a) = 2π/c + C_η(c), with Λ_y = ηπ/Δx
| c | → 0 | 1 | 4 | 16 | 64 | ∞ (pole) |
|---|---|---|---|---|---|---|
| C_1/2 | 0.569 | 0.566 | 0.556 | 0.523 | 0.443 | −0.094 |
| C_1 | 0.948 | 0.940 | 0.916 | 0.844 | 0.708 | 0.060 |
| C_2 | 1.204 | 1.189 | 1.149 | 1.035 | 0.854 | 0.144 |

The square lattice with parabolic dispersion gives C = 1.139 independent of c. The largest reachable a is 0.94Δx (η = 1), approached very slowly: a/Δx = 0.29 already needs c = 16.

## Targets (Mora–Castin equation of state, µ = 1)
| na² | n/µ | a/ξ | Ω/(µ²A) | c at Δx = ξ/4 (η = 1) | c at Δx = ξ/8 (η = 1) |
|---|---|---|---|---|---|
| 1e-6 | 0.529 | 0.0014 | −0.2745 | 1.47 | 1.76 |
| 1e-5 | 0.432 | 0.0048 | −0.2256 | 2.08 | 2.70 |
| 1e-4 | 0.333 | 0.0173 | −0.1761 | 3.59 | 5.86 |
| 1e-3 | 0.235 | 0.065 | −0.1265 | 13.0 | at pole |
| 1e-2 | ~0.15 | 0.26 | — | none | none |

The c columns assume balanced cutoffs and are for orientation only: realistic runs use M ≈ L_y/2ξ, so recalibrate.

## Realistic sizing (na² = 1e-4, a = 0.0173ξ)
| L_y/ξ | M | Δx/ξ | Λ_y ξ | ΔxΛ_y | c_M (R1) | c, first order | M_max | n L_y Δx |
|---|---|---|---|---|---|---|---|---|
| 2 | 1 | 1/2 | 4.7 | 2.4 | 3.29 | 2.30 | 10 | 0.33 |
| 2 | 1 | 1/4 | 4.7 | 1.2 | 3.29 | 2.71 | 10 | 0.17 |
| 4 | 2 | 1/4 | 3.9 | 0.98 | 2.99 | 2.57 | 21 | 0.33 |
| 8 | 4 | 1/4 | 3.5 | 0.88 | 2.84 | 2.49 | 41 | 0.67 |
| 16 | 8 | 1/4 | 3.3 | 0.83 | 2.77 | 2.45 | 83 | 1.33 |
| 16 | 8 | 1/2 | 3.3 | 1.67 | 2.77 | 2.20 | 83 | 2.66 |

Other cylinder couplings (R1): L_y = 8ξ gives c_4 = 2.84 and c_8 = 3.98. Narrow cylinder (E7): at L_y = 1.5ξ, c_M = 3.87, 5.60, 7.96 for M = 1, 2, 3 (M_max ≈ 7.7); at L_y = ξ, 5.16, 8.76, 16.4.

## Mean field and Bogoliubov of the projected model
- GP, (χ, d) = (1, 1): α² = µL_yΔx/2c, E/A = −µ²/4c, n = µ/2c.
- Bogoliubov: E/A = −µ²/4c + e_fl, with e_fl = (1/(2L_yΔx)) Σ_{|k|≤M} ∫_{−π}^{π} dθ/2π [E − e − µ], E = √(e(e + 2µ)), e = ε(θ)/Δx² + k_y². e_fl does not depend on c.
- Circular cutoff check: e_fl = −(µ²/16π)[ln(2Λ²/µ) − ½].

## Quadratic toy model (step T of `06`)
H = ∫d²x [∇ψ†·∇ψ + µψ†ψ + λ(ψψ + ψ†ψ†)] in the mixed basis (D6), stable for µ > 2|λ| (Karanikolaou et al., arXiv:2006.13143). It is exactly solvable at every (r, M, L_y), and it is the Bogoliubov theory of the projected model at (µ_toy, 2λ) = (µ, µ), which is how the Gaussian tables of this note were obtained.

- Energy per slice of H_code: e = 2^r · ½ Σ_{|k|≤M} ∫dθ/2π (E_k − A_k), with A_k = 4^r ε(θ) + k_y² + µ and E_k = √(A_k² − 4λ²).
- ⟨a†_{n,k} a_{n,k}⟩ = ⟨(A_k/E_k − 1)/2⟩_θ and ⟨a_{n,k} a_{n,−k}⟩ = −⟨λ/E_k⟩_θ.
- The ground state is a product over the sectors {0}, {+1, −1}, …: every bond of the chain has the entropy of the cut between slices, S_slice, except the bond between the sites +k and −k, which costs S_split(k) more.
- Fock truncation is variational (the truncated H is P H P for normal-ordered operators): energies of the truncated model lie above e.

Values at µ = 2, λ = 0.5, L_y = 4, without Fock truncation (**verified**: three exact routes agree to 4e-12, a fourth independent code reproduces every digit, and the MPS reproduces them within its truncations, `wMixedBasisMPS/test/test_toy.jl`):

| r | M | e per slice | N_0 | N_±1 | S_slice | S_split(1) | P(K_A = 0) | P(K_A = ±1) each |
|---|---|---|---|---|---|---|---|---|
| 1 | 0 | −0.072037117176 | 0.012113336316 | – | 0.028677648523 | – | 1 | 0 |
| 1 | 1 | −0.157207887641 | 0.012113336316 | 0.003110444996 | 0.040587166 | 0.010612817 | 0.998556259 | 7.213495e-4 |
| 1 | 2 | −0.201432225533 | 0.012113336316 | 0.003110444996 | 0.042267779 | 0.010612817 | 0.998395463 | 7.212915e-4 |
| 2 | 2 | −0.234478009850 | 0.006245 | 0.001650 | 0.044340 | 0.0037 | 0.998224 | – |

Also e = −0.073879061977 at (µ, λ, r, M) = (1, 0.4, 1, 0). At M = 2, S_split(2) = 0.003781 (r = 1).

Truncations needed (discarded weight 1e-6 / 1e-8 / 1e-10, from the exact Schmidt spectrum; **derived**): at (r, M) = (1, 1), χ = 12 / 23 / 47 for the cut between slices and d_0 = 7 (1e-8) or 9 (1e-10), d_1 = 4; at (1, 2), χ = 17 / 41 / 103. The k = 0 site is the demanding one: its reduced state is a squeezed thermal state, not diagonal in Fock, while a site k ≠ 0 is exactly thermal.

Measured with the MPS (one seed, `notebooks/toy_model`, energy error E − e per slice, always positive; **verified** against the exact values above):
- M = 0, r = 1: 5.8e-9 at d_0 = 9, floor 7e-10 at d_0 ≥ 11 (χ = 11); at χ = 4 / 7 / 12 with d_0 = 12, 9.4e-6 / 8.7e-8 / 3.6e-10.
- M = 1, r = 1, d_0 = 9, d_1 = 5: 4.9e-5 / 6.5e-6 / 7.4e-7 / 2.9e-7 at χ = 16 / 22 / 34 / 40, then a plateau at 2.0e-7 up to χ = 64 (attributed to the Fock cutoffs, **estimate**). The error sits 2 to 3 orders of magnitude above the exact discarded weight at the same χ.
- Same at r = 0 (d_0 = 11) and r = 2 (d_0 = 8), χ = 46: 2.5e-7 and 8.4e-7. At L_y = 8, χ = 64: 3.4e-6. At M = 2 (d_0 = 8, d_k = 4), χ = 82: 2.3e-5, plateau from χ ≈ 58.
- Without the K_y symmetry at M = 1: 1.7e-5 at χ = 16, 3.7e-7 at χ = 34 (26 times the wall time of the symmetric run of the same χ, indicative).

Cutoff dependence (**derived**, checked numerically by one code):
- r → ∞ at fixed M: e(r) − e(∞) = W λ² β6 Δx + O(Δx²), with the same β6 = 0.17381 as the contact (ratio 1.00000 at r = 10). At r = ∞ and M = 0, e = −(b/6π)[(a² + b²)E(m) − 2a²K(m)], a² = µ − 2|λ|, b² = µ + 2|λ|, m = 1 − a²/b² (complete elliptic integrals).
- Both cutoffs to infinity: e/L_y diverges as −(λ²/2π) ln Λ, i.e. µ² ln2/8π per doubling at the Bogoliubov point, the drift of `02`. At fixed r it converges in M (the log needs both cutoffs).

## Measured (12 Dec 2026)
Numbers produced by `wMixedBasisMPS`, to be reproduced by any later code. None of the targets above was changed. Sources: `runs/coupling/twobody.json`, `runs/coupling/runs.jsonl`, `runs/cylinder/runs.jsonl`, `runs/mpo/data.json`; figures in `notebooks/coupling.ipynb`, `mpo.ipynb`, `cylinder.ipynb`. µ = 1, a = 0.0173ξ, D6.

**Two-body calculator** (**verified** against the tables above unless stated).
- Contact matrix S (D6): eigenvalues 1.1548, 0.10292, 5.466e-4, 1.185e-7, the other five zero.
- R1′ couplings of the sizing table (same rows): 2.445, 2.752, 2.596, 2.512, 2.469, 2.273. They stay within 0.05 of the first-order values at Δx = ξ/4 and 0.15 at ξ/2; R1 is 12 to 34 % larger.
- Plane against cylinder (exit test 6 of `03`): relative mismatch of c_1D 2.2e-4 / 5.3e-4 at M = 4 and 5.7e-5 / 1.3e-4 at M = 8 (c = 1 / c = 4, η = ½).
- Energy dependence: ρ6 = 0.0619 at first order in c (limit κ → 0), growing with the coupling: 0.065 at cΔx = 2, 0.074 at cΔx = 8 (**derived**, one code).
- Matching at κ² = µ instead of κ → 0 moves the R1′ coupling from 2.596 to 2.620 at (L_y, M, r) = (4, 2, 2), and the quasi-1D grand potential ω_YY(µ, c_1D(κ))/L_y by +0.5 % at L_y = 1.5ξ and +1.1 % at L_y = 2ξ.

**Two bosons in a cylinder of length 20ξ, L_y = 2ξ, µ = 0** (ED of the projected model against the Bethe ansatz in a box with hard walls at c_1D = 1.0787; **verified**, two codes). Relative error of the interaction shift E_2 − 2E_1:

| Δx | 1 | 1/2 | 1/4 | 1/8 |
|---|---|---|---|---|
| R1′, M = 0 | 5.8e-3 | 7.6e-4 | 9.6e-5 | 1.2e-5 |
| R1′, M = 1 | 5.9e-3 | 6.5e-4 | 8.3e-5 | – |
| R1, M = 0 | 6.2e-2 | 2.8e-2 | 1.4e-2 | 6.7e-3 |
| R1, M = 1 | 1.2e-1 | 6.8e-2 | 3.7e-2 | – |

At Δx = ξ/2 the shift with R1′ is 0.053606, 0.053600, 0.053600, 0.053601 for M = 0..3 (Bethe 0.053565); at the fixed bare coupling of M = 0 it is 0.05361, 0.05053, 0.04950, 0.04900.

**1D bench E1** (µ = 1, target c = 8, `LL_D6_minimal` optimised, `LL_D6` evaluated; relative error on ω, extrapolated linearly in 1/ξ_χ² over the two largest χ where there are two):

| r | 2 | 3 | 4 |
|---|---|---|---|
| fixed c = 8 | 3.15e-2 (χ ≤ 32) | 1.56e-2 (χ = 16) | 7.9e-3 (χ = 16) |
| c0(r) | 1.15e-3 (χ ≤ 64) | 1.5e-4 (χ ≤ 32) | ≤ 3.4e-4 (χ = 16, not converged in χ) |

Ratios: 2.0 at fixed c, 7.6 at c0(r) between r = 2 and 3. The "expected error" row above (8e-4, 1e-4) is the right order of magnitude, 40 to 50 % low. Raw points at c0: r = 2: 1.400e-3, 1.196e-3, 1.158e-3 at χ = 16, 32, 64 (ξ_χ = 24, 57, 142 ξ); r = 3: 4.08e-4, 1.95e-4 at χ = 16, 32.

**MPO** (**verified**): distinct strings per window 134, 1 939, 8 294, 22 151, 46 462 for M = 0..4; bond dimensions on the bonds of the cell [190, 186, 173] (M = 1), [352, 352, 334, 322, 301] (M = 2); minimal ranks [155, 157, 140] and [279, 291, 287, 277, 244]; states between slices by charge: 11 per K ∈ [−M, M] for each ΔN = ±1, 7 per Q ∈ [−2M, 2M] for each ΔN = 0, ±2; smallest kept / largest discarded relative singular value 3.4e-4 to 6e-4 / 7.5e-14 (D6), 3.8e-6 / 4.8e-12 (D8, M = 0); residual of the certificate ≤ 1.2e-13 for M ≤ 4 at r = 2.

**Narrow cylinder E7** (L_y = 1.5ξ, Δx = ξ/4, d_0 = 6, d_k = 3, K_y, χ = 32; grand potential per unit length; Yang–Yang at c_1D = 1.5960: −0.329627, n L_y = 0.56417):

| M | 0 | 1 | 2 |
|---|---|---|---|
| R1′: c | 2.238 | 2.992 | 3.431 |
| R1′: E per length | −0.329398 | −0.329352 | −0.329364 |
| ξ_χ / ξ | 53 | 9.1 | 8.9 |
| bare coupling of M = 1 kept | −0.292720 | −0.329352 | −0.340972 |

n L_y = 0.5637, 0.5637, 0.5638 with R1′. Not converged in χ for M ≥ 1 (entanglement error of order 2e-4).

**Three recipes against the truncation, A1** (L_y = 2ξ, χ = 32, Ω/A; "fixed" keeps the R1′ coupling of (M, r) = (1, 1), c = 2.445; quasi-1D reference ω_YY(µ, c_1D)/L_y = −0.199290):

| (M, r) | (1, 1) | (1, 2) | (2, 1) | (2, 2) |
|---|---|---|---|---|
| R1′ | −0.198930 | −0.199071 | −0.198936 | −0.199076 |
| fixed | −0.198930 | −0.209766 | −0.207123 | −0.221398 |
| R1 | −0.174517 | −0.185373 | −0.163895 | −0.178220 |
| Bogoliubov of the projected model, R1′ | −0.19087 | −0.18957 | −0.19120 | −0.18970 |

Every one of these states sits 2e-5 to 4e-4 above ω_YY(µ, c_1D(c; r, M, L_y))/L_y computed with the 1D coupling of its own bare coupling and truncation (**verified** for the 12 states): at L_y = 2ξ the gas is quasi-1D and the two-body calculator predicts the many-body energy to that accuracy, whatever the recipe.

**Reference configuration** (L_y = 4ξ, M = 2, Δx = ξ/4, R1′: c = 2.596, d_0 = 6, d_k = 3, K_y, one seed):

| χ | 16 | 24 | 32 | 48 | 64 |
|---|---|---|---|---|---|
| Ω/A | −0.177958 | −0.178716 | −0.178989 | −0.179180 | −0.179230 |
| n | 0.33018 | 0.33180 | 0.33247 | 0.33290 | 0.33300 |
| ξ_χ / ξ | 2.9 | 4.4 | 5.5 | 8.6 | 12.5 |
| S, cut between slices | 0.286 | 0.362 | 0.403 | 0.474 | 0.533 |
| wall time (s, 4 threads, busy machine) | 501 | 841 | 1172 | 2400 | 3431 |

Extrapolated in 1/ξ_χ²: Ω/A = −0.17928, n = 0.3331 (**estimate**: one truncation, no extrapolation in M, r or L_y). For comparison: Mora–Castin on the infinite plane −0.17619 and 0.3333; with the Bogoliubov finite-size term ΔFS = −0.0037 below, −0.1799; Bogoliubov of the projected model −0.17449 and 0.3251. At χ = 64: occupations per site 0.3264 (k = 0), 0.00288 (each of ±1), 0.00044 (each of ±2), i.e. 2.0 % of the density outside k = 0; P(K_A) = 0.99643, 1.64e-3 (each of ±1), 1.4e-4 (each of ±2); ⟨K_A²⟩ = 4.4e-3.

**Production grid E10** (R1′, K_y, d_0 = 6 or 8, d_k = 3; every M grown from M = 0 with `grow_modes`, `recalibrate`, `seed_sectors`; χ = 24, 32, 48, M = 3 stopping at 32 for L_y ≥ 3ξ; 49 states on 21 truncations, 2 h 50 of optimisation; `notebooks/production.ipynb`). Ω/A extrapolated linearly in 1/ξ_χ² over the two largest χ, with in brackets its distance to the best variational value, in units of the last digit:

| L_y/ξ | Δx | M = 0 (χ = 16) | M = 1 | M = 2 | M = 3 |
|---|---|---|---|---|---|
| 2 | ξ/2 | −0.199173 | −0.199033(20) | −0.19911(11) | – |
| 2 | ξ/4 | −0.199195 | −0.199182(22) | −0.19934(19) | −0.19941(29) |
| 3 | ξ/2 | −0.185689 | −0.184145(25) | −0.18432(6) | – |
| 3 | ξ/4 | −0.185497 | −0.184013(32) | −0.18432(14) | −0.1846(8) |
| 4 | ξ/2 | −0.183050 | −0.179196(22) | −0.17948(13) | – |
| 4 | ξ/4 | −0.182827 | −0.178934(37) | −0.17936(21) | −0.1791(4) |

Bare couplings at Δx = ξ/4, M = 0..3: 2.060, 2.752, 3.178, 3.473 (L_y = 2ξ); 1.843, 2.439, 2.828, 3.114 (3ξ); 1.710, 2.242, 2.596, 2.866 (4ξ).

Retained values (M = 2, Δx = ξ/4; **estimate**, uncertain by 2 on the last digit, dominated by χ) against the references:

| L_y/ξ | Ω/A | n | quasi-1D ω_YY(µ, c_1D)/L_y | Mora–Castin + ΔFS | Ω/(quasi-1D) − 1 | Ω/(MC + ΔFS) − 1 | n/n_MC − 1 |
|---|---|---|---|---|---|---|---|
| 2 | −0.1993 | 0.3530 | −0.199290 | (not applicable) | +3e-4 | – | +5.9e-2 |
| 3 | −0.1843 | 0.3378 | −0.185516 | −0.184046 | −6.4e-3 | +1.5e-3 | +1.4e-2 |
| 4 | −0.1794 | 0.3334 | −0.182824 | −0.179900 | −1.9e-2 | −3.0e-3 | +3.5e-4 |

(Ω − Ω_MC) L_y³ = −0.220 and −0.203 at L_y = 3 and 4ξ, against −ζ(3)c_s/2π = −0.271 at leading order (−0.212 and −0.238 with the correction of ΔFS). At L_y = 4ξ: na² = 0.998e-4 and E/N a² = 1.383e-4, 2.4 % below diffusion Monte Carlo on the plane at 1e-4. Resolution: |Ω(ξ/4) − Ω(ξ/2)| ≤ 2.7e-4 on the nine truncations, with either sign; at M = 0 the error against Yang–Yang goes from 2.2e-4 to 3e-6 (L_y = 4ξ) and from 1.7e-4 to 2e-5 (3ξ). The truncation (4, 2, 2) reached by a random start up to χ = 64 gives −0.17928 (table above).

At χ = 48, M = 2: density outside k = 0: 0.6 %, 1.3 %, 2.0 % for L_y = 2, 3, 4ξ; 1 − P(K_A = 0) = 3.0e-4, 1.4e-3, 3.6e-3; ⟨K_A²⟩ = 3.5e-4, 1.7e-3, 4.4e-3.

**Entanglement** (**estimate** from the same runs): the entropy of the cut between slices follows S ≈ S_0 + (1/6) ln ξ_χ with S_0 ≈ 0.11 for all cylinders run (L_y = 1.5 to 4ξ, M = 1, 2), and M = 0 at L_y = 1.5ξ sits on the same line; the term 0.05 L_y/ξ of `04` is not resolved at L_y ≤ 4ξ.

**Local dimensions** (L_y = 2ξ, M = 1, Δx = ξ/2, χ = 24): Ω/A − Ω/A(d_0 = 10, d_k = 5) = 3.2e-4, 5.9e-7, 2e-12 for (d_0, d_k) = (4, 2), (5, 3), (8, 4).

**Shifted basis** (L_y = 2ξ, M = 1, Δx = ξ/2, fixed bare coupling, χ = 16; e_fl = −0.08861): at c = 0.2 (n L_y Δx = 2.6) and d_0 = 6, Ω/A + µ²/4c = −0.08800 with α frozen at α_GP = 1.581 and −0.08797 with α recentred on ⟨a⟩ (1.597); the unshifted basis with d_0 = 6 gives Ω/A = −0.98 instead of −1.338. At c = 0.1 (n L_y Δx = 5.1) and d_0 = 8, recentred (α = 2.244 against 2.236): −0.08836.

**Path to a truncation** (L_y = 2ξ, target (M, r) = (2, 2), χ = 32, R1′ at every step): M = 0 at Δx = ξ/2 (χ = 16, Ω/A = −0.199173), refined in x (−0.199195 after optimisation), grown to M = 1 (χ = 24, −0.198964) and M = 2 (χ = 32, −0.198937), 7 minutes in all; direct optimisation −0.199076. Without `seed_sectors` after each growth: −0.18041 and −0.17611.

**Refinement in x at M ≥ 1** (L_y = 2ξ, M = 1, d_0 = 6, d_k = 3, K_y; ground state at ξ/2 refined twice with `refine_x`, recalibrated and optimised with L-BFGS at each resolution; `notebooks/refinement.ipynb`). The state with two slices per cell has the grand potential of the state it comes from to 4e-8 (ξ/2 → ξ/4) and 3e-9 (ξ/4 → ξ/8) at the same bare coupling (**verified**: the embedding is exact, tested to 1e-12 on random states); projected on one slice per cell and with the new coupling it starts 1.6 % and 0.7 % above the optimum.

| Δx | ξ/2 | ξ/4 | ξ/8 |
|---|---|---|---|
| R1′: c | 2.4446 | 2.7517 | 2.9774 |
| R1′, χ = 24 | −0.198941 | −0.199063 | −0.199143 |
| R1′, χ = 32 | −0.198983 | −0.199127 | −0.199215 |
| R1′, χ = 48 | −0.199017 | −0.199162 | −0.199256 |
| ξ_χ / ξ at χ = 48 | 19.1 | 7.5 | 3.4 |
| R1′, extrapolated in 1/ξ_χ² (χ = 32, 48) | −0.19903 | −0.19918 | −0.19929 |
| R1 (c = 3.2856), χ = 24 | −0.174135 | −0.185372 | −0.191838 |

R1 decreases monotonically (exit test of E9; steps in a ratio 1.74, Richardson of order 1: −0.1983). R1′ goes down by 1.4e-4 and 0.9e-4 per level at every χ: the resolution error at ξ/4 is 1e-4 (**estimate**; no law, the bond-dimension error grows with r at fixed χ). The R1 state at ξ/2 comes from the expansions alone and is in the sector trap below (−0.174496 by direct optimisation, A1 table). Quasi-1D reference −0.199290. At M = 2 the refinement from ξ/2 gives −0.198667 at ξ/4, χ = 24.

**Sectors of the bonds** (L_y = 2ξ, M = 1, Δx = ξ/4, χ = 24, K_y ⇒ states on the bond between slices): expansions alone (0 ⇒ 17, +1 ⇒ 1, −1 ⇒ 6), Ω/A = −0.198103, converged; cut from 36 states (17, 3, 4), −0.199050; cut from 48 (17, 4, 3), −0.199041; expansions then 5 sweeps of two-site IDMRG (16, 4, 4), −0.199063; refined from ξ/2, −0.199063; direct from a random state, −0.199038. At M = 2: −0.198714 (expansions and IDMRG), −0.198667 (refined), −0.198707 (grown from M = 0), −0.198971 (random state with a wide range of sectors).

**End of the optimisation, A11** (same truncation, from one state at χ = 24): VUMPS 30 iterations −0.199049700 (64 s), 150 iterations −0.199049714 (319 s), L-BFGS −0.199049714 (46 s), 5 sweeps of IDMRG2 −0.199071922 (100 s, sectors changed). From the trapped state (−0.198102): VUMPS and L-BFGS −0.198103, IDMRG2 −0.199026 (73 s).

**Matching energy, A2** (same truncation): κ² = µ gives c = 2.7725 instead of 2.7517 and Ω/A = −0.198414 (χ = 24), −0.198476 (χ = 32) against −0.199050, −0.199112: +6.4e-4 at both χ; the quasi-1D value at its zero-energy 1D coupling moves by the same amount (−0.198649). **Complex tensors, A9**: −0.1990497143 for both scalar types, 666 s against 251 s.

**D8 against D6, A3.** Two bosons (L_y = 2ξ, R1′, relative error of the shift, ED against the Bethe ansatz):

| Δx | 1 | 1/2 | 1/4 | 1/8 |
|---|---|---|---|---|
| D6, M = 0 | 5.8e-3 | 7.6e-4 | 9.6e-5 | 1.2e-5 |
| D8, M = 0 | 1.3e-3 | 1.5e-4 | 1.9e-5 | 2.4e-6 |
| D6, M = 1 | 5.9e-3 | 6.5e-4 | −8.3e-5 | – |
| D8, M = 1 | 1.3e-3 | 1.7e-5 | −1.7e-4 | – |

The M = 1 line of the two-boson table above gives the absolute value at ξ/4; the sign is negative. M = 1 minus M = 0 is −1.1e-4, −1.8e-4 (D6) and −1.4e-4, −1.9e-4 (D8) at ξ/2, ξ/4: not an error of the x basis. Many bosons on the narrow cylinder (L_y = 1.5ξ, M = 0, χ = 32, relative error against Yang–Yang −0.219752): D6 2.5e-3 (ξ/2), 7.0e-4 (ξ/4); D8 1.7e-3, 2.6e-4. R1′ couplings of D8: 2.1681, 2.2757 (D6: 2.0991, 2.2377). At L_y = 2ξ, M = 1, ξ/2, χ = 24: D8 −0.198900, D6 −0.198941. Slice-graded MPO of D8: 84 states (M = 0), [375, 367, 332] (M = 1), [677, 681, 663, 639, 580] (M = 2), residual ≤ 9e-14.

**Cost** (one thread, quiet machine): one VUMPS iteration 0.21 s (M = 0, χ = 16), 0.55 s (M = 1, χ = 24, K_y), 2.5 s (same without symmetry), 0.81 s (M = 2, χ = 24); the same M = 0 problem with the 45 one-dimensional levels of `wMPS.LL_D6_minimal` costs 0.75 s. Building the certified MPO: 0.1, 0.9, 4.5, 21 s for M = 1..4.

## 2D equation of state at T = 0
- Fixed µ (Mora–Castin), with ε_µ = 1/ln[8/(µa²e^{2γ+1})] (0.124 at na² = 1e-4) and I ≈ 1.0005:
  Ω/A = −(µ²/16π)[1/ε_µ + ½ + (8I/π)ε_µ],  n = (µ/8π)[1/ε_µ + (8I/π)ε_µ + (4I/π)ε_µ²].
- Fixed n, with Y = 1/|ln(na²)|: e = E/A = 4πn²Y[1 − Y|ln Y| + (2γ + ½ + ln π)Y].

## Diffusion Monte Carlo (Pilati et al.), E/N in units of 1/a²
| na² | hard disks | soft disks R = 5a | 4πna²Y | second order |
|---|---|---|---|---|
| 1e-6 | 9.103(5)e-7 | 9.09(1)e-7 | 9.096e-7 | 9.21e-7 |
| 1e-5 | 1.108(2)e-5 | 1.106(1)e-5 | 1.092e-5 | 1.125e-5 |
| 1e-4 | 1.417(1)e-4 | 1.415(1)e-4 | 1.364e-4 | 1.450e-4 |
| 1e-3 | 1.981(4)e-3 | 1.972(1)e-3 | 1.819e-3 | 2.047e-3 |
| 1e-2 | 3.296(5)e-2 | 3.057(2)e-2 | 2.729e-2 | 3.48e-2 |

## Cylinder physics
- Narrow cylinder (µL_y² ≪ (2π)²): Lieb–Liniger with density nL_y and c_1D = 2π/(L_y ln(L_y/2πa)); finite-energy correction 1/(2c_1D(κ)) ≈ 1/(2c_1D) − ζ(3)κ²L_y³/(32π³).
- Finite size (Bogoliubov, 5 Dec note, not adopted yet): ΔFS ≈ −ζ(3)c_s/(2πL_y³)[1 − 1.94(ξ/L_y)²], c_s = √(2µ).
- Gaussian diagnostics of a cut between slices (Δx = ξ/2, M = L_y/2ξ), independent of c at this order:

| L_y/ξ | 8 | 12 | 16 | 24 | 32 |
|---|---|---|---|---|---|
| S_{k≠0} | 0.118 | 0.255 | 0.411 | 0.750 | 1.108 |
| P(K_A = 0) | 0.981 | 0.956 | 0.927 | 0.863 | 0.799 |
| P(K_A = ±1), each | 0.0076 | 0.0157 | 0.0233 | 0.0353 | 0.0436 |
| ⟨K_A²⟩ | 0.035 | 0.121 | 0.290 | 0.982 | 2.33 |

- Gaussian potential (ablation A12): ln(σ/a) = 1/λ − ln 2 + γ/2 + O(λ), λ = V0σ²/2; a/σ = 0.209, 0.584, 1.007 for λ = 0.5, 1, 2.
