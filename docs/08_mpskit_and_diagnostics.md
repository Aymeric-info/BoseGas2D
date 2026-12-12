# MPSKit practicalities and diagnostics

## Version
wMPS pins MPSKit 0.13 through `AntoineTilloy/MPSKit.jl#dense-blas`, which makes contractions with large MPOs much faster: use it. The notes below come from reading the v0.14.1 source; what step T executed on the pinned version (0.13.10) is listed in "Executed on the toy model". Check every name against the pinned version: `JordanMPOTensor`, `changebonds`, `OptimalExpand`, `RandExpand`, `GradientGrassmann`, `IDMRG2`, `correlation_length`, `transfer_spectrum`, `marek_gap`, `QuasiparticleAnsatz`.

## Executed on the toy model (step T, MPSKit 0.13.10 `dense-blas`)
- **Multi-site Jordan MPO.** `InfiniteMPOHamiltonian(Ws::Vector{<:Matrix})` fails for any cell of more than one site when an identity entry links two levels whose spaces are both still unknown (`@assert missing == missing`, `operators/mpohamiltonian.jl`). Workaround: give the level spaces instead of deducing them, and pass `JordanMPOTensor`s (`wMixedBasisMPS.jordan_mpo`). A one-line fix belongs in the fork.
- **What the environments need:** the same number of levels on every bond; every site upper triangular in that common labelling; the identity on the two corners. An inner level may have the identity on its diagonal at some sites of the cell only. With the identity at every site MPSKit takes it for a second "done" level and returns a wrong energy without an error (`jordan_mpo` refuses it).
- **Charges:** for an entry `V_in ⊗ P ← P ⊗ V_out`, a† on a site of mode k needs q_out = q_in + k. The dense basis of `U1Space(m·k ⇒ 1)` is the Fock order for both signs of k.
- **`expectation_value(ψ, H)` is the sum over the cell** (energy per slice), and `correlation_length` is in units of the cell.
- Heterogeneous graded physical spaces, Float64, VUMPS, `GradientGrassmann`, `changebonds(ψ, H, OptimalExpand(; trscheme = truncrank(n)), envs)`, `entropy`, `entanglement_spectrum` (a `SectorVector`, iterate with `pairs`) all work on a K_y-graded cell.
- **VUMPS is a coarse first stage only.** Near its fixed point it can stall for hundreds of iterations around a Galerkin error of 1e-4 to 1e-6, and below ~1e-9 its dynamic tolerance asks the environments for a residual of 1e-14, under their round-off floor (2e-14 to 3e-14 here): every linear solve then runs to its last iteration ("GL failed to converge" warnings). Stopping VUMPS at 1e-4 and finishing with L-BFGS gave the same state 4 times faster. This is hypothesis H1 below, seen at r = 1.
- Without symmetry, VUMPS stalls on the 3-site cell (Galerkin error 9e-3 after 1000 iterations) where the K_y-graded one converges.

## Executed on the interacting gas (steps E5 to E9, MPSKit 0.13.10 `dense-blas`)
- **Levels need not be one-dimensional.** A `JordanMPOTensor` level can carry any graded space, and an entry between two such levels is an ordinary four-leg tensor. The quartic MPO uses 7 levels (`05`): the environments then cost a few dense contractions per site instead of one pass per state, and the effective Hamiltonian contracts 5 dense blocks.
- **A diagonal entry that is not the identity is allowed** when the level lacks one on at least one site of the cell: `isemptylevel` is then true and no linear system is solved for that level (`environments/infinite_envs.jl`). This is what the slice grades rely on.
- A level that has no state on some bond (grade 4 between two slices) still needs a space there: a neutral one-dimensional space that nothing reaches.
- **Finite cylinders** take the same site tensors, the first with the "not started" row only and the last with the "done" column only, built directly as `JordanMPOTensor`s with the spaces given (`automaton_mpo(...; nslices)`).
- **Symmetries:** `U1Irrep` (K_y), `U1Irrep ⊠ U1Irrep` (N, K_y) and `Trivial` all work for the MPO; finite DMRG in a sector (N, K) needs a random initial state with about 20 states per sector (2 leave DMRG2 in an excited state, `finite_groundstate`).
- A random `InfiniteMPS` with charged virtual sectors at M = 0, where every site is neutral, is a sum of disconnected states and gives meaningless numbers without any error.
- `SparseArrays` and `TensorKit` both export `permute`: import `sparse` only.
- `correlator` of this version wants operators with a utility leg; `g1` contracts the transfer matrices itself.
- First runs: at L_y = 2, M = 1, r = 1 the chain VUMPS → expansions → L-BFGS reaches χ = 34 in 6 minutes (one process, 8 BLAS threads, compilation included) with no "GL failed to converge" warning.
- **Where the time goes** (profiled, one thread, quiet machine; values in `07` "Measured"). Nothing blocks: the environments take 0.02 to 0.13 s and one application of the effective Hamiltonian 1 to 3.5 ms at χ = 24, but a state needs a few hundred VUMPS and L-BFGS iterations because of the gapless mode, each VUMPS iteration costing ~50 applications per site. Three things made the first series several times longer than needed, all fixed in `notebooks/cylinder/runs.jl`: converging with L-BFGS at every intermediate bond dimension (now only at the recorded ones, `groundstate(...; finish = false)` in between), expansions by a third of χ (now by half), and a gradient tolerance of 1e-6 to 1e-7 (1e-5 leaves an energy error ~1e-10). A fourth is the machine: sixteen runs at once on eight cores multiplied every time by 3 to 5.
- For 1D runs prefer `bose_cylinder` at M = 0 to `wMPS.LL_D6_minimal` for the optimisation: same operator (1e-12), 7 levels instead of 45, 3.5 times faster per VUMPS iteration (the block-sparse contraction over one-dimensional levels dominates at small χ).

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
- `expectation_value` of a multi-site cell is the sum over the cell (tripled-cell test, `wMixedBasisMPS/test/test_mpo.jl`).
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
