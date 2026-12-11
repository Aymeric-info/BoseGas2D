---
paths:
  - "**/*.jl"
  - "**/Project.toml"
---

# Julia code in this workspace

- Element type: build tensors, MPOs and MPS with `Float64` explicitly (MPSKit and wMPS default to
  `ComplexF64`; all matrix elements here are real). Complex only for the ablation A9.
- Always pass `μ` and `c` (and `r`, `cutoff`) as keywords to wMPS constructors: defaults are
  µ = 2.0, c = 1.0, r = 0.
- Physical constants and wavelet data in one place: reuse `wMPS.K6`, `wMPS.Γ4_D6`,
  `wMPS.boson_alphabet`, `wMPS.exact_mpo_data`; do not retype coefficients.
- Normal-ordered on-site operators only (`(a⁺)ᵖ aᑫ` from truncated matrices).
- Energies you report: evaluate with a certified MPO (`exact_model(model)` in 1D; residual ≤ 1e-12
  in 2D). Energies recorded during optimisation are those of the optimised MPO.
- Threads: `BLAS.set_num_threads(1)` when parallelising over the cell sites with Julia threads.
- Names of MPSKit API come from the pinned version (MPSKit 0.13, `dense-blas` fork): check a name
  in `~/.julia/packages/MPSKit/*/src` or with `names(MPSKit)` before using it; the notes were
  written from v0.14.1.
- Unicode identifiers follow wMPS (`μ`, `Γ4`, `ψ`, `χ`). The code uses the Greek mu `μ` (U+03BC),
  the notes the micro sign `µ` (U+00B5). Julia treats both as the same identifier, but grep does
  not: search the code for `μ`, the notes for `µ`.
- Style of wMPS: docstrings say what a function computes, its conventions (units, prefactors) and
  what it returns; comments are rare and explain only the non-obvious *why*; `####` banners split
  long files into sections. No commented-out code, no comments restating the code.
- Every printed number of a run also goes on a `RUNLOG key=value ...` line (see `/log-run`).
- A syntax check runs automatically after each edit of a `.jl` file (hook); tests do not, run them
  with `/test-loop`.
