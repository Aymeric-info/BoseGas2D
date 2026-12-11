# The cylinder MPO

## What wMPS already provides (`wMPS/src/models.jl`)
`boson_alphabet`, `LL_terms`, `exact_mpo_data`, `mpo_data_residual`, `exact_mpo_matrix`, `exact_mpo_hamiltonian`. They build an exact Jordan-form MPO from a window term list, as follows:
- the internal states are bases of the "rows" of partially completed terms, one SVD per (grade, charge);
- the blocks are read off as "append one operator" maps, with no linear solve;
- the result is block bidiagonal, hence nilpotent and upper triangular, as MPSKit needs;
- the residual is checked on every term.

In 1D D6 this gives 45 instead of 562 (`@mpoham`); the absolute minimum is 36. Limits to lift: a one-site unit cell only (`InfiniteChain(1)`), a single U(1) charge, and a homogeneous physical space.

## 1. Term list (`cylinder_terms`, step E3)
All monomials of H_{r,M} (`01`) as strings over a per-site alphabet, like `LL_terms`.
- Position p = W·n + slot(k).
- Sum over all Γ4 offsets and all (k1, k2, k3), with k4 = k1 + k2 − k3 and |k4| ≤ M (no modulo).
- **Anchor each monomial on its leftmost slice**, not its leftmost site. Slice grading requires it.
- Keep exact coefficients. Prefactors range from 2^{3r}K to 2^{2r}cΓ4/L_y. In 1D this spread already pushed zero singular values above `@mpoham`'s threshold, creating spurious levels at large r and c. Normalise per block in the automaton instead.
- Check: quartic monomials per window = 369, 7 011, 31 365, 85 239, 180 441 for M = 0..4. The list is Hermitian, and at M = 0 it is identical term by term to `LL_terms` at c/L_y.

## 2. Automaton with a W-site cell (step E4)
- W bonds per cell, one basis per bond.
- Classify prefixes at each bond by (slice grade, ΔN, ΔK_y). The slice grade is the number of slices elapsed since the anchor: 7 levels, namely start, g = 0..4, end.
- Classify by ΔN too, even though the MPS only imposes K_y: every internal state then has definite charges. MPSKit virtual levels carry the K_y charge.
- Per class: normalise columns, extract a row-space basis by SVD, and read the blocks between successive bases (exactly the logic of `exact_mpo_data`).
- Why the rank stays linear: the contact is local in y, so the automaton only remembers collective operators. These are a†_{n,K} (8 states per K ∈ [−M, M]), pair channels P†_Q = Σ_k a†_{n,k} a†_{m,Q−k} (6 per Q ∈ [−2M, 2M]) and density channels ρ_q = Σ_k a†_{n,k+q} a_{l,k} (6 per q). This is the bosonic analogue of the "complementary operators" of Motruk et al.

| M | 0 | 1 | 2 | 3 | 4 |
|---|---|---|---|---|---|
| exact rank, cut between slices: 36 + 104M | 36 | 140 | 244 | 348 | 452 |
| exact rank, max over cell, order (0, +1, −1, …) | 36 | 157 | 291 | 421 | 551 |
| slice-graded construction: 45 + 128M | 45 | 173 | 301 | 429 | 557 |

For M = 1 the exact ranks at the three bonds of the cell are [140, 155, 157]. D8: 62 + 192M. These are structural values, independent of r, c and L_y (verified by two codes up to M = 4).

## Must
- **Grade by slices, not by sites.** Site grading splits the sum over k and makes D_MPO ∝ M².
- **Upper triangular site by site and nilpotent over the cell**, as `JordanMPOTensor` / MPSKit environments require. Executed on the toy model of step T (`jordan_mpo`: tripled M = 0 cell, and M = 1, 2 with carry levels that pass with the identity over the sites of the other modes); for the slice-graded quartic automaton itself it is still *read only*. See `08` for what MPSKit requires of the matrices.
- **Certify:** residual ≤ 1e-12 on all monomials (46 444 for M = 4). For M ≥ 2 a term-by-term MPO is too large to serve as a reference, so the residual is the certificate. Report energies with the certified MPO.
- **Conditioning:** with normalised columns, keep the smallest kept singular value ≥ 1e-4. The existing check warns if a discarded direction exceeds 1e-14. In the ΔN = ±1 sector the 8th singular value sits at 9e-11 of the first, so the rank tolerance must stay below that.
- Keep W sparse: 1e3 to 4e3 nonzeros per site.

## Advice
- Don't chase the minimal 36 + 104M by merging grades: you gain ~20 % for a thinner numerical margin, the same trade-off as 45 vs 36 in 1D.
- **Free unit test: the twist θ.** k_y → (2πk + θ)/L_y gives H(θ) = H(0) + (2θ/L_y)(2π/L_y)K̂_y + (θ²/L_y²)N̂, an exact identity in the truncated basis. In the K_y = 0 sector, e(θ) − e(0) = nθ²/L_y² exactly, at any r, M and χ. It tests the constructor, not the physics.
- Design hooks to keep possible without implementing them now:
  - one-body coefficients given as a function of (n, k), and a per-slice k window instead of a global M (gauge fields, moving-condensate test);
  - a per-pair-channel coupling c_Q (rank 36 + 104M + 24M²).
- Cheaper variants are ablations only (A4):
  - cutting the interaction at range 3: 26 + 72M, dropped weight 4.6e-4, only 25–30 % faster;
  - the "localised" regulator Γ4 → on-site: 10 + 16M, but a different model with no bound for H_M.
