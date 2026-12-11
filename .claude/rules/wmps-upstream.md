---
paths:
  - "wMPS/**"
---

# wMPS is upstream code: read, do not modify

`wMPS/` is a submodule pointing to mollykaplan/wMPS, which we cannot push to. Use it as is.
- Do not edit files under `wMPS/` (except locally to debug, reverted afterwards). Extend it from
  `wMixedBasisMPS` instead: call its internals as `wMPS.exact_mpo_data`, `wMPS.LL_terms`, etc.
- If a change in wMPS is really needed (bug, missing hook), stop and tell the user: the path is a
  fork + `git submodule set-url` (README), or an issue upstream.
- `wMPS/README.md` documents the public API, the minimal MPOs and the "reporting energies" rule;
  `wMPS/test/` pins the behaviour. `src/models.jl` is 1500 lines: use `/codemap` and targeted reads.
- Slow pieces: `LL_D8` (bond dimension 2466) takes minutes to optimise; its tests only run with
  `WMPS_SLOW_TESTS=true`.
