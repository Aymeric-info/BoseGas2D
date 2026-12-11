# MPSKit practicalities and diagnostics

## Version
wMPS pins MPSKit 0.13 through `AntoineTilloy/MPSKit.jl#dense-blas`, which makes contractions with large MPOs much faster: use it. The notes below come from reading the v0.14.1 source, never from running it. Check every name against the pinned version: `JordanMPOTensor`, `changebonds`, `OptimalExpand`, `RandExpand`, `GradientGrassmann`, `IDMRG2`, `correlation_length`, `transfer_spectrum`, `marek_gap`, `QuasiparticleAnsatz`.

## Optimisation chain (suggested)
1. Warm up at small χ.
2. Repeat "short VUMPS (10–30 iterations) → `changebonds` with `OptimalExpand` → VUMPS" up to the target χ.
3. Finish with `GradientGrassmann` (L-BFGS) at fixed χ. The 1D paper does this because VUMPS becomes unstable near convergence at high r; `find_groundstate_t` in wMPS records both kinds of run.

Facts behind this choice:
- VUMPS is single-site, updates the whole cell in parallel, never changes χ or sectors, and needs an injective state.
- `OptimalExpand` is the only informed expansion for an `InfiniteMPS`. It can open new K_y sectors, but costs a two-site step, with d1·d2 up to 36–81 next to the k = 0 site. So expand rarely and coarsely (5–10 % of χ per step).
- `RandExpand` is cheap but blind to sectors.
- `IDMRG2` grows χ but converges slowly with a gapless mode.

## Settings
- Instantiate Float64 explicitly; the default is ComplexF64.
- Use Julia threads over the sites of the cell with `BLAS.set_num_threads(1)` (OpenBLAS). Watch memory with nested tasks.
- Environment memory ≈ 2 × W × D_MPO × χ² × 8 bytes, i.e. 7.7 GB at (M, χ) = (3, 400) without symmetry.
- Check how `expectation_value` normalises a multi-site cell (sum or mean): that is the purpose of the tripled-cell test of E5.
- Always climb from small r and small M. Multigrid experience says that local minima appear at small Δx without a good starting point; a random start at r = 6 does not converge in 1D.

## The VUMPS instability at high r (untested hypotheses)
- H1, scale conditioning: kinetic terms are 4^r K while the physical density is O(µ²/c), so the Galerkin residual is floored at machine precision × 4^r.
- H2: cancellations in the regularisation of the environments.
- H3: the gapless phase mode makes the transfer matrix nearly degenerate.
- H4: the parallel update of the cell.

Cheap probes in 1D: shift H by the energy per site, disable dynamic tolerances, compare GradientGrassmann alone with the full chain as r grows, and compare the residual with the stationarity test below.

## Error control
- **Never use the variance of the continuum H:** it is infinite for D6 (s is in H¹ but not H²). The variance with respect to H_{r,M}, whose MPO is exact, only measures the entanglement error.
- **Extrapolation order:** χ, then r, then M, then L_y. Every extrapolation loses the variational bound, so report both the best variational energy and the extrapolated value.
- **χ:** extrapolate in ξ_χ (and the transfer-matrix gap), not in χ. The phase-mode error is estimated to be small (~ u/(12π L_y ξ_χ²)); the dominant error should come from truncating the gapped modes. Fit E = E∞ + A ξ_χ^{-2} + B·w(χ), with w the truncated weight. The asymptotic law ξ_χ ∝ χ^{1.344} only applies once χ ≫ e^{0.22 L_y/ξ}.
- **r:** Richardson extrapolation, E∞ ≈ 2E_{r+1} − E_r for R1 (order 1) and (8E_{r+1} − E_r)/7 for order 3 (R1′ in 1D). The refinement gain E_r − E_{r+1} is the natural estimator.
- **Do not extrapolate the order parameter.** ⟨a_{n,0}⟩ ∝ ξ_χ^{−1/4K} drifts invisibly. Extrapolate Ω and n, and always report ξ_χ.

## Cheap diagnostics
- **Stationarity (envelope theorem):** for a converged MPS, ∂E/∂µ = −⟨N⟩ and ∂E/∂c = ⟨Ô⟩. Two neighbouring runs in µ or c test the optimiser independently of the Galerkin residual, which is polluted by the 4^r scale.
- **±K_A symmetry:** real tensors impose T·R_y, not R_y alone, and R_y maps K_A to −K_A. In the ground state the Schmidt spectra of the K_A and −K_A sectors must coincide. An asymmetry means an unconverged run or badly initialised sectors.
- At weak coupling, compare the measured P(K_A) and ⟨K_A²⟩ with the Gaussian table in `07`. This is an end-to-end test of the MPO, the charges and the basis.
- The mode order can be checked a posteriori with the two-site mutual information.
