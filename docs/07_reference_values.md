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
