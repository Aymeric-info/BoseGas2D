# The cylinder MPO

## What wMPS already provides (`wMPS/src/models.jl`)
`boson_alphabet`, `LL_terms`, `exact_mpo_data`, `mpo_data_residual`, `exact_mpo_matrix`, `exact_mpo_hamiltonian`. They build an exact Jordan-form MPO from a window term list, as follows:
- the internal states are bases of the "rows" of partially completed terms, one SVD per (grade, charge);
- the blocks are read off as "append one operator" maps, with no linear solve;
- the result is block bidiagonal, hence nilpotent and upper triangular, as MPSKit needs;
- the residual is checked on every term.

In 1D D6 this gives 45 instead of 562 (`@mpoham`); the absolute minimum is 36. Limits to lift: a one-site unit cell only (`InfiniteChain(1)`), a single U(1) charge, and a homogeneous physical space.

All three are lifted in `wMixedBasisMPS`: `cylinder_terms` (`src/terms.jl`), `slice_automaton` (`src/automaton.jl`), `automaton_mpo` and `bose_cylinder` (`src/hamiltonian.jl`). `notebooks/mpo.ipynb` shows the result.

## 1. Term list (`cylinder_terms`, step E3)
All monomials of H_{r,M} (`01`) as strings over a per-site alphabet, like `LL_terms`.
- Position p = W·n + slot(k).
- Sum over all Γ4 offsets and all (k1, k2, k3), with k4 = k1 + k2 − k3 and |k4| ≤ M (no modulo).
- **Anchor each monomial on its leftmost slice**, not its leftmost site. Slice grading requires it.
- Keep exact coefficients. Prefactors range from 2^{3r}K to 2^{2r}cΓ4/L_y. In 1D this spread already pushed zero singular values above `@mpoham`'s threshold, creating spurious levels at large r and c. Normalise per block in the automaton instead.
- Check: quartic monomials per window = 369, 7 011, 31 365, 85 239, 180 441 for M = 0..4, i.e. 369 Σ_Q N(Q)² with N(Q) the number of pairs of total momentum Q (**verified**). The list is Hermitian, and at M = 0 it is identical term by term to `LL_terms` at c/L_y. Several monomials give the same operator string: 134, 1 939, 8 294, 22 151, 46 462 distinct strings for M = 0..4.
- Independent check of the prefactors and of the momentum sum (`test_terms.jl`): the energy of a coherent state ψ(x, y) = 2^{r/2} Σ_k α_k e_k(y) is 2^r Σ_k (k_y² − µ) α_k² + 2^{2r} c ∫dy |φ|⁴, by quadrature from the continuum Hamiltonian.

## 2. Automaton with a W-site cell (step E4)
- W bonds per cell, one basis per bond.
- Classify prefixes at each bond by (slice grade, ΔN, ΔK_y). The slice grade is the number of slices elapsed since the anchor: 7 levels, namely start, g = 0..4, end.
- Classify by ΔN too, even though the MPS only imposes K_y: every internal state then has definite charges. MPSKit virtual levels carry the K_y charge.
- Per class: normalise columns, extract a row-space basis by SVD, and read the blocks between successive bases (exactly the logic of `exact_mpo_data`). The class is (ℓ, ΔN, ΔK_y) with ℓ = gW + b the length of the prefix: grading by slices does not mean one basis per slice grade, but that all the sites of the anchor slice share the grade.
- **Levels for MPSKit: one per slice grade, not one per state** (executed). Each of the 7 levels (start, g = 0..4, end) carries a graded space holding all the states of that grade on that bond (20 to 110 states for M ≤ 2). Inside a slice a site maps a grade to itself, a diagonal entry of the Jordan matrix that is not the identity; the first site of the slice maps g to g+1. No level has a diagonal entry on every site, so MPSKit treats every level as "empty" and solves nothing. With one level per state, a labelling common to all bonds and upper triangular on every site would need W times more levels, because the map between two bases of the same grade is dense.
- Why the rank stays linear: the contact is local in y, so the automaton only remembers collective operators. These are a†_{n,K} (8 states per K ∈ [−M, M]), pair channels P†_Q = Σ_k a†_{n,k} a†_{m,Q−k} (6 per Q ∈ [−2M, 2M]) and density channels ρ_q = Σ_k a†_{n,k+q} a_{l,k} (6 per q). This is the bosonic analogue of the "complementary operators" of Motruk et al.

| M | 0 | 1 | 2 | 3 | 4 |
|---|---|---|---|---|---|
| exact rank, cut between slices: 36 + 104M | 36 | 140 | 244 | 348 | 452 |
| exact rank, max over cell, order (0, +1, −1, …) | 36 | 157 | 291 | 421 | 551 |
| slice-graded construction: 45 + 128M | 45 | 173 | 301 | 429 | 557 |

For M = 1 the exact ranks at the three bonds of the cell are [140, 155, 157] (in chain order: [155, 157, 140], the cut between slices last). D8: 62 + 192M. These are structural values, independent of r, c and L_y (verified by two codes up to M = 4; `test_automaton.jl` reproduces 36, [155, 157, 140] and 45 + 128M for M = 0..4).

Slice-graded dimensions on every bond of the cell (the last one between slices), as built: M = 1: [190, 186, 173]; M = 2: [352, 352, 334, 322, 301]; M = 3: [500, 512, 502, 494, 474, 458, 429]; M = 4: [648, 664, 664, 662, 642, 634, 614, 594, 557]. D8: 84 at M = 0.

## Must
- **Grade by slices, not by sites.** Site grading splits the sum over k and makes D_MPO ∝ M².
- **Upper triangular site by site and nilpotent over the cell**, as `JordanMPOTensor` / MPSKit environments require. Executed on the toy model of step T (`jordan_mpo`: tripled M = 0 cell, and M = 1, 2 with carry levels that pass with the identity over the sites of the other modes) and on the slice-graded quartic automaton (`automaton_mpo`, one level per grade; **verified** against a term-by-term evaluation to 1e-14 and against exact diagonalisation of finite cylinders to 1e-12, `test_hamiltonian.jl`). See `08` for what MPSKit requires of the matrices.
- **Certify:** residual ≤ 1e-12 on all monomials (46 462 distinct strings for M = 4). For M ≥ 2 a term-by-term MPO is too large to serve as a reference, so the residual is the certificate. Report energies with the certified MPO. As built: the residual is relative to the largest coefficient of the same degree (the one-body 2^{3r}K must not set the scale of the quartic terms), it comes with the check that every prefix lies in the span of its states (which excludes spurious terms by construction), and `bose_cylinder` throws above 1e-12. Measured: ≤ 1e-13 for M = 0..4 at r = 2, 9e-13 at worst (r = 8, c = 0.01, M = 2).
- **Conditioning:** with normalised columns, keep the smallest kept singular value ≥ 1e-4. The existing check warns if a discarded direction exceeds 1e-14. In the ΔN = ±1 sector the 8th singular value sits at 9e-11 of the first, so the rank tolerance must stay below that. As built: columns alone are not enough, since the one prefix of a class that also starts a hopping (2^{3r}K) hides the others at high r and weak coupling (two states lost at r = 6, c = 0.05, L_y = 16). The rank is read after scaling the rows too, which does not change their span: the smallest kept direction is then 3e-4 to 6e-4 for M = 0..4 at any (r, c, L_y), the largest discarded one 1e-13 (the accuracy of the tabulated Γ4; 5e-12 for D8, whose smallest kept one is 4e-6), and the tolerance is 1e-8. The basis itself takes its dominant directions from the unscaled matrix, so that the large rows keep their accuracy.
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
