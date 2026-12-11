# Regularising the coupling: a in, c out

This is the main new physics compared with the 1D paper. Get it right before anything else.

## Why c alone means nothing in 2D
In D dimensions [c] = length^{D−2}. In 2D, c is a pure number and the contact is marginal:

1/T(E = −2κ²) = 1/(2c) + (1/8π) ln(1 + Λ²/κ²) → ∞ as Λ → ∞.

At fixed c, refining kills the interaction and converges to the free gas, whose grand potential at µ > 0 is unbounded. At Bogoliubov level, Ω/A drops by µ² ln2/(8π) ≈ 0.028 µ² per doubling of the cutoffs, forever. That is ~15 % of Ω per doubling in the target regime. Each energy is still a variational bound, but of a sequence with no physical limit.

**Must: never run a 2D calculation at fixed c**, except ablation A1, whose purpose is to show this drift.

## Scattering length and the pole
Low-energy physics only sees a: 1/T(E = −2κ²) = (1/8π) ln(4e^{−2γ}/(κ²a²)). The dilute gas depends on na² only. Matching the two gives c(Λ) = 2π / ln(2e^{−γ}/(Λa)), with a Landau pole at Λa = 2e^{−γ} ≈ 1.12. The repulsive zero-range gas is an effective theory, valid for √n ≪ Λ ≲ 1/a. Useful window: na² ~ 1e-6 to 1e-3, bare c ~ 1 to 15.

## The natural regulator is M
At fixed M and continuous x, the model H_M is a 1D Bose gas with 2M+1 components. It is well defined and bounded below for c > 0, because the contact is relevant in 1D. Every 1D wMPS guarantee holds at fixed M: H_{r,M} is the Galerkin projection of H_M, its energies are upper bounds, monotone in r, and refinement works. The 2D logarithm lives entirely in the M dependence: each closed transverse channel ±k adds 1/(4|k_y|L_y) to 1/T, and the sum over 0 < |k| ≤ M is H_M/4π.

**Result 1 (derived + verified).** At energies ≪ (2π/L_y)², H_M reduces to Lieb–Liniger for k = 0 with 1/(c_1D L_y) = 1/c + H_M/2π. A 2D gas of scattering length a on the cylinder has c_1D = 2π / (L_y ln(L_y/2πa)). Hence

c_M(a) = 2π / (ln(L_y/2πa) − H_M),  pole at M_max ≈ 0.09 L_y/a.

**Result 2 (finite r, first order).** 1/(c_1D L_y) = 1/c + H_M/2π − β_N (2M+1)Δx/L_y + O(Δx²), with β6 = 0.1738 and β8 = 0.1298. No Galerkin basis can go below β = 1/π². At M = 0 this explains, with no free parameter, the slope −1 of the 1D paper's error: the code simulates Lieb–Liniger at c_eff(r) = c + β c² 2^{−r} + …, not at c.

## Calibration recipes
| recipe | coupling | properties | use |
|---|---|---|---|
| R1 | c_M(a), independent of r | strict upper bound for H_M, monotone in r, error O(Δx) | control |
| first order | 1/c = [ln(L_y/2πa) − H_M]/2π + β_N(2M+1)2^{−r}/L_y | valid only if ΔxΛ_y ≪ 1 | indicative only |
| R1′ | solve c_1D(c; r, M, L_y) = 2π/(L_y ln(L_y/2πa)) exactly (`03`) | bound for each H_{r,M}, not across resolutions; error expected O(Δx³) | production |

- In realistic setups (M ≈ L_y/2ξ), ΔxΛ_y ≈ 0.8 to 2.4, so the first-order formula is out of range. R1′ is on the critical path.
- Recommendation: run both R1 and R1′. The gap between them measures the scale error.
- **Must: recalibrate c at every change of (r, M, L_y)**, including inside refinement and M-growth loops. Otherwise successive levels describe different physics.

## Validity guard (must)
Refuse c ≤ 0 or infinite, M ≥ M_max ≈ 0.09 L_y/a, a > 0.3 Δx. Warn if Δx > ξ/4. In the target regime, M ≪ M_max everywhere and the active constraint is a ≲ 0.3 Δx.

## Inputs and outputs
Inputs: (µ, a, L_y) plus truncations. c and the density n are outputs, so na² is an output too: report the measured pair (na², E/N · a²). To aim at a given na², pick a from the target table in `07`.

## Mean field at the bare coupling is not the physics
At na² = 1e-4 and Δx = ξ/4 (c = 3.59), Gross–Pitaevskii gives Ω/A = −0.070 µ² and n = 0.14 µ. The exact equation of state gives −0.176 µ² and 0.33 µ. Only mean field plus fluctuations is universal. The (χ = 1, d = 1) test checks the code, not the physics.

## Options not adopted yet (see `09`)
- Matching T at the pair energy E = −2µ (κ*² = µ) instead of κ → 0 removes the leading regulator error at Bogoliubov level. Keep κ* as a parameter of the calculator, default κ → 0.
- A coupling c_Q depending on the pair's total transverse momentum fixes the Galilean defect of the sharp k cutoff, but raises the MPO rank by 24M². Not now.
