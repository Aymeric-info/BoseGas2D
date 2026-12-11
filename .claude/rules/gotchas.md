# Known pitfalls (keep one line each; `/retro` adds to this list)

- Julia env: `wMPS/Manifest.toml` is not committed. On a new machine:
  `julia --project=wMPS -e 'using Pkg; Pkg.instantiate()'` (≈ 2 min the first time). Julia 1.13 here.
- Submodules are checked out on a detached HEAD after `git submodule update`: `git switch main`
  inside before committing (`/bump`).
- First call of anything MPSKit is slow (compilation): ≈ 100 s for `wMPS/test/test_minimal.jl`.
  Batch checks in one Julia process.
- `@mpoham` (`LL_D6`, `LL_D8`) cuts singular values at an absolute 1.8e-12: prefactors are applied
  after the split, otherwise spurious levels appear at large r and c (wMPS README).
- `expectation_value` of an `InfiniteMPOHamiltonian` on a multi-site cell: check sum vs mean
  (E5 tripled-cell test) before comparing energies per slice.
- A D6 state's continuum-H variance is infinite (s ∈ H¹ \ H²): never use it as an error estimate.
- Python on this Mac (python.org build) has no root certificates: scripts use certifi or
  `/etc/ssl/cert.pem` (see `.claude/skills/papers/scripts/arxiv.py`).
- Semantic Scholar rate-limits anonymous calls (HTTP 429): retry later or set `S2_API_KEY`.
