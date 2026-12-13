# Known pitfalls (keep one line each; `/retro` adds to this list)

- Julia env: `wMPS/Manifest.toml` is not committed. On a new machine:
  `julia --project=wMPS -e 'using Pkg; Pkg.instantiate()'` (≈ 2 min the first time). Julia 1.13 here.
  Same for `wMixedBasisMPS` and `notebooks` (three environments). `Pkg` reorders the keys of
  `[sources]` in `Project.toml`: do not commit that noise.
- Submodules are checked out on a detached HEAD after `git submodule update`: `git switch main`
  inside before committing (`/bump`).
- First call of anything MPSKit is slow (compilation): ≈ 100 s for `wMPS/test/test_minimal.jl`.
  Batch checks in one Julia process.
- `@mpoham` (`LL_D6`, `LL_D8`) cuts singular values at an absolute 1.8e-12: prefactors are applied
  after the split, otherwise spurious levels appear at large r and c (wMPS README).
- `expectation_value` of an `InfiniteMPOHamiltonian` on a multi-site cell is the sum over the cell
  (energy per slice); `correlation_length` is in units of the cell.
- MPSKit's `InfiniteMPOHamiltonian(Ws)` fails for cells of several sites: build with
  `wMixedBasisMPS.jordan_mpo`. Never give an inner level the identity at every site of the cell.
- VUMPS: coarse stage only (tol ~1e-4, bounded maxiter), then L-BFGS; pushed below ~1e-9 it floods
  "GL failed to converge" and crawls. VUMPS and L-BFGS never open a K_y sector: start small and use
  `groundstate(...; expansions = n)`.
- Two Julia runs at once fight for the BLAS threads (timings ×4 to ×10): one heavy process at a
  time, and check `ps` for a stray run before timing anything.
- A D6 state's continuum-H variance is infinite (s ∈ H¹ \ H²): never use it as an error estimate.
- Julia literal trap: `2E1` and `2e1` are the number 20.0, not `2 * E1`. Write the product explicitly
  when a variable is called `E1`, `e2`, … (cost one wrong "physics" test in step E6).
- `SparseArrays` and `TensorKit` both export `permute`: `using SparseArrays: sparse`.
- A random `InfiniteMPS` with charged virtual sectors at M = 0 (all sites neutral) is a sum of
  disconnected states: energies and entropies are meaningless, with no error. Use `ky_space(n)`.
- After `grow_modes`, call `seed_sectors` before optimising: otherwise the state converges to the
  ground state *without* the new modes (no error, an energy 10 % too high).
- `refine_x` conserves the energy only for the state with two slices per cell (`single_site = false`);
  the projection on one slice per cell changes it by up to a few per cent at coarse r. After it,
  optimise with L-BFGS alone (`vumps_maxiter = 0`): at Δx ≤ ξ/8 VUMPS costs 4 s per iteration and stalls.
- VUMPS and L-BFGS never move states between K_y sectors: a χ reached by expansions alone can be a
  trap (energy 5e-3 too high, converged, no error). Expand to 1.5χ and cut back with
  `wMPS.trunc_bonds` (`expand_to` in `notebooks/cylinder/runs.jl`); check that the sectors ±K of the
  bond between slices have similar sizes.
- Windows: `julia` is not on the PATH of the app's shell; `~/bin/julia` is a wrapper to the winget
  install. Jobs started with `nohup … &` are found again by the pid they print (`runlib.jl`), not by
  their command line. Notebooks run with the local `.venv` (uv, Python 3.13): `.venv/Scripts/python`.
- Load on the user's PC (8 cores): at most 2–3 Julia processes and ~6–8 threads in total, the rest
  queued one at a time (`notebooks/queue.sh`; `BLAS_THREADS` sets the threads of a run).
  Sixteen runs at once made the machine unusable.
- Wall time estimates: a gapless 1D run at χ = 32, r = 2 takes ~8 min with gradient tolerance 1e-5,
  ten times more at 1e-7 for no gain in energy; r ≥ 5 from a random state does not finish.
- Python on this Mac (python.org build) has no root certificates: scripts use certifi or
  `/etc/ssl/cert.pem` (see `.claude/skills/papers/scripts/arxiv.py`).
- Semantic Scholar rate-limits anonymous calls (HTTP 429): retry later or set `S2_API_KEY`.
- wPEPS: a real tensor with PEPSKit's `RotateReflect` symmetry is reflection positive and cannot leave
  the mean-field energy for a condensate (no error, a converged −1 for hard-core bosons): use
  `C4vSymmetry(D)` (twisted), contracted with `environment(...; alg = :generic)`.
- wPEPS: a generic CTMRG started from a random real environment can converge to a wrong fixed point
  (energy off by factors, `converged = true`): let `environment` start from the identity (no `env0`),
  and read `info.energy_2χ` / `info.reliable` of `groundstate`.
