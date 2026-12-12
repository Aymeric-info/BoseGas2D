# Concept map: notion → design note → code → test

Symbols are given by name, not line number: locate them with `scripts/jlsymbols.py <name>`.
"(to write)" marks code planned by the roadmap that does not exist yet; the step that creates it is
given. Update this file when such code appears (the `/retro` skill checks it).

## Physics and conventions
| notion | design note | code | test / reference |
|---|---|---|---|
| units ħ = 2m = 1, µ = 1, ξ = 1/√µ, Δx = 2^-r | `docs/01` Units | — | — |
| contact convention c ψ†ψ†ψψ ↔ potential 2c δ, T = 2c at Born order | `docs/01` Units (must) | — | `docs/03` test 1 |
| H_code = 2^r H (energy per slice = density per unit length) | `docs/01`; `wMPS/README.md` "The model" | `LL_terms` (`wMPS/src/models.jl`) | `test_models.jl` |
| kinetic coefficients K (D6, D8) | `docs/01` Coefficients | `wMPS.K6`, `wMPS.K8` (`models.jl`) | `test_data.jl` |
| four-point overlaps Γ4 (9×9×9 for D6, 369 nonzero) | `docs/01` | `wMPS.Γ4_D6`, `Γ4_D8`, `load_coefficients`, `wMPS/data/*.h5` | `test_data.jl` |
| scaling function s(x) on a dyadic grid | — | `scaling_function`, `sxdata` (`correlators.jl`), `scaling_moments` (`models.jl`) | `test_correlators.jl` |
| cylinder, mixed basis ψ(x,y) = Σ s_n(x) e_k(y) a_{n,k} | `docs/01` Cylinder; Motruk et al. 1512.03318 | `Cylinder`, `ky`, `cellsize` (`wMixedBasisMPS/src/layout.jl`); `cylinder_terms` (`terms.jl`) | `test_layout.jl`, `test_terms.jl` |
| momentum conservation without modulo, \|k_i\| ≤ M | `docs/01` Rules | `cylinder_terms` (`wMixedBasisMPS/src/terms.jl`) | `test_terms.jl` (counts 369 Σ_Q N(Q)², coherent state against the continuum functional) |

## Coupling: a in, c out
| notion | design note | code | test / reference |
|---|---|---|---|
| why c means nothing alone in 2D; pole; H_M regulator | `docs/02` | — | — |
| calibration recipes R1, first order, R1′ | `docs/02` Calibration recipes | `calibrate`, `BoseGas`, `recalibrate` (`wMixedBasisMPS/src/twobody.jl`, `params.jl`) | `test_twobody.jl` "calibration recipes", `test_params.jl` |
| validity window guard `check_window` (must) | `docs/02` Validity guard; `docs/06` E0 | `check_window`, `max_modes`, `cutoffs` (`wMixedBasisMPS/src/params.jl`) | `test_params.jl` |
| projected T-matrix, c ↔ a calculator | `docs/03` | `contact_matrix`, `TwoBodyKernel`, `ghat_cylinder`, `ghat_plane`, `coupling_1d`, `plane_constant`, `contact_beta` (`wMixedBasisMPS/src/twobody.jl`, `wavelets.jl`) | `test_twobody.jl` (exit tests 1–6); `notebooks/coupling.ipynb` |
| improved 1D coupling c0(r) | `docs/03` test 4; `docs/07` "Improved 1D coupling" | `lieb_liniger_coupling`, `effective_coupling` (`twobody.jl`); E1 runs in `notebooks/coupling/runs.jl` | c0 = 5.90, 6.80, 7.36, 7.67 for r = 2..5 (`test_twobody.jl`) |
| c_1D = 2π/(L_y ln(L_y/2πa)) on the cylinder | `docs/02`, `docs/03` test 6 | `cylinder_coupling_1d` (`twobody.jl`) | two bosons against the Bethe ansatz (`test_twoparticles.jl`, `lieb_liniger_box`); plane ↔ cylinder mismatch set by M (`docs/03` test 6) |

## Operators and MPO
| notion | design note | code | test / reference |
|---|---|---|---|
| normal-ordered on-site alphabet (a†)^p a^q, identity first | `docs/01` Rules | `boson_alphabet` (`models.jl`) | `test_minimal.jl` |
| window term list (strings over the alphabet, anchored on the leftmost site) | `docs/05` | `LL_terms`, `onebody_terms` | `test_minimal.jl` |
| exact automaton: one SVD per (grade, charge), Jordan form | `docs/05` "What wMPS already provides" | `exact_mpo_data`, `mpo_data_residual`, `exact_mpo_matrix`, `exact_mpo_hamiltonian`, `finite_mpo_hamiltonian`, `operator_charge`, `mpo_entry` | residual < 1e-13 (`test_minimal.jl`) |
| minimal 1D MPO (D6: 45, D8: 84) vs `@mpoham` (562, 2466) | `wMPS/README.md` "Which constructor" | `LL_D6_minimal`, `LL_D8_minimal`, `LL_wavelet_minimal` | `test_minimal.jl` "bond dimensions" |
| exact `@mpoham` MPO for reporting energies | `wMPS/README.md` "Reporting energies" | `LL_D6`, `LL_D8`, `LL_D6_hamiltonian`, `exact_model` | `test_models.jl` |
| cylinder term list `cylinder_terms` (369, 7011, 31365, … quartic monomials) | `docs/05` §1 | `cylinder_terms`, `TermList`, `adjoint_string` (`wMixedBasisMPS/src/terms.jl`) | `test_terms.jl` (M = 0 ≡ `LL_terms(c/L_y)`) |
| slice-graded automaton, W-site cell, rank 36 + 104M | `docs/05` §2 | `slice_automaton`, `SliceAutomaton`, `rowspace_basis`, `automaton_residual`, `spurious_residual`, `minimal_ranks`, `bond_dimensions` (`wMixedBasisMPS/src/automaton.jl`) | `test_automaton.jl` (45 + 128M, minimal [155, 157, 140] at M = 1, residual ≤ 1e-12); `notebooks/mpo.ipynb` |
| complementary operators (pair channels P†_Q, density channels ρ_q) | `docs/05` §2 | not explicit: they are the states of `slice_automaton`, see their charges in `notebooks/mpo.ipynb` | — |
| trap / Gaussian well (finite chains) | `wMPS/README.md` | `LL_D6_trap*`, `LL_D6_gaussian*`, `trap_matrix`, `potential_matrix`, `gaussian_matrix` | `test_trap.jl` |
| quadratic test model | `wMPS/README.md` | `quad_model`, `quad_model_D8` | `test_models.jl` |
| quadratic toy model on the cylinder, exact Bogoliubov solution | `docs/06` step T; `docs/07` "Quadratic toy model"; Karanikolaou et al. 2006.13143 | `quad_cylinder`, `quad_jordan`, `quad_energy`, `quad_occupation`, `dispersion` (`wMixedBasisMPS/src/toy.jl`) | `test_mpo.jl`, `test_toy.jl` |
| MPO of the interacting gas: one level per slice grade, certified, infinite or finite, symmetries K_y / (N, K_y) / none | `docs/05` §2; `docs/08` "Executed on the interacting gas" | `automaton_mpo`, `term_mpo`, `bose_cylinder`, `NKy`, `charged_space` (`wMixedBasisMPS/src/hamiltonian.jl`) | `test_hamiltonian.jl` (LL at M = 0, term by term, twist, ED) |
| exact diagonalisation of the term list at fixed (N, K_y) | `docs/06` E5 (iii), E6 | `fock_basis`, `ed_hamiltonian`, `ed_groundstate` (`wMixedBasisMPS/src/ed.jl`); `finite_groundstate` (`groundstate.jl`) | `test_hamiltonian.jl`, `test_twoparticles.jl` |
| Jordan MPO with a W-site cell, heterogeneous physical spaces, K_y charges on the levels | `docs/05` Must; `docs/08` Settings | `jordan_mpo`, `mpo_entry` (`wMixedBasisMPS/src/mpo.jl`) | `test_mpo.jl` (three independent constructions, 1e-12) |

## State, symmetry, optimisation
| notion | design note | code | test / reference |
|---|---|---|---|
| chain layout, mode order (0, +1, −1, +2, …), K_y sectors, real tensors | `docs/04` | `modes`, `slot`, `mode_space`, `physical_spaces` (`layout.jl`), `ky_space`, `random_mps` (`groundstate.jl`) in wMixedBasisMPS | `test_layout.jl`; ablations A7–A9 (`docs/06`) |
| U(1) particle number on finite chains | `wMPS/README.md` | `symmetry = U1Irrep` in every constructor | `test_u1.jl` |
| local dimensions d_0, d_k; shifted Fock basis for k = 0 | `docs/04` | keyword `α` of `bose_cylinder` / `automaton_mpo`, `local_operators` (`wMixedBasisMPS/src/hamiltonian.jl`); `gross_pitaevskii` (`reference.jl`) | `test_shifted.jl` |
| entanglement budget (area law in L_y) | `docs/04`; `docs/07` Cylinder physics | — | Gaussian estimate only |
| VUMPS → changebonds(OptimalExpand) → GradientGrassmann | `docs/08` Optimisation chain | `groundstate` (`wMixedBasisMPS/src/groundstate.jl`); `find_groundstate_t` (`wMPS/src/timing.jl`) | `test_toy.jl`; `test_timing.jl` |
| timing histories (wall time, energy, Galerkin error / gradient norm) | `wMPS/README.md` Return values | `find_groundstate_t`, `add_histories`, `add_histories_kf`, `optimize_t` | `test_timing.jl` |
| VUMPS instability at high r (H1–H4) | `docs/08` | — | — |
| multi-site cell normalisation of `expectation_value` (sum over the cell) | `docs/08` Settings; `docs/06` E5 (ii) | `jordan_mpo` docstring | `test_mpo.jl` "expectation_value is the sum over the cell" |

## Refinement (r → r+1) and M-growth
| notion | design note | code | test / reference |
|---|---|---|---|
| D6 refinement circuit (scaling mode n → 2n..2n+5) | `wMPS/README.md` "When to refine"; paper 2606.23823 | `MPSrefine`, `Afock`, `Vfock`, `h6`, `single_site`, `trunc_bonds` (`refinement.jl`) | `test_refinement.jl` |
| refine + L-BFGS between levels | `wMPS/README.md` | `refinement_alg`, `refine_optim` | `test_refinement.jl` |
| finite-chain refinement, vacuum projection p | `wMPS/README.md` Finite chains | `MPSrefine_finite`, `finite_groundstates` (`finite.jl`) | `test_refine_finite.jl`, `test_finite.jl` |
| refine_x and grow_M with recalibration of c | `docs/04` Moving between truncations; `docs/06` E9 | `grow_modes`, `refine_x` (any M: `apply_pair!`, `reorder!`, `one_slice_candidates`), `seed_sectors` (`wMixedBasisMPS/src/transitions.jl`), `recalibrate` | `test_transitions.jl` (energy conserved to 1e-11 and 1e-10) |

## Observables and diagnostics
| notion | design note | code | test / reference |
|---|---|---|---|
| g1(x) = ⟨ψ†(x)ψ(0)⟩, density of a finite chain | `wMPS/README.md` | `continuum_density`, `onebody_operators` (`correlators.jl`) | `test_correlators.jl` |
| g2 / density-density ⟨ψ†ψ†ψψ⟩ | `wMPS/README.md` | `nn_correlator`, `transfer`, `close_environment` | `test_correlators.jl` |
| Tonks–Girardeau limit (box, trap) | `wMPS/README.md` | `box_levels`, `tg_box_density`, `trap_levels`, `tg_trap_density` | `test_finite.jl` |
| stationarity ∂E/∂µ = −⟨N⟩, ±K_A symmetry, P(K_A) | `docs/08` Cheap diagnostics | `measure`, `occupations`, `momentum_weights`, `condensate_amplitude`, `g1` (`wMixedBasisMPS/src/observables.jl`) | Gaussian table in `docs/07`; `test_toy.jl`, `test_observables.jl` |
| extrapolation order χ → r → M → L_y; Richardson in r | `docs/08` Error control; `docs/06` E10 | in the notebooks (`notebooks/coupling.ipynb`, `notebooks/cylinder.ipynb`): linear in 1/ξ_χ² | — |
| never the variance of the continuum H (infinite for D6) | `docs/08` Error control | — | — |

| exact references without MPS: Yang–Yang, two bosons in a box, Mora–Castin, projected GP and Bogoliubov | `docs/07` | `lieb_liniger`, `lieb_liniger_box`, `mora_castin`, `gross_pitaevskii`, `bogoliubov_fluctuation`, `bogoliubov` (`wMixedBasisMPS/src/reference.jl`) | `test_reference.jl` |

## Reference numbers
All targets are in `docs/07_reference_values.md`: Lieb–Liniger (µ = 1; c = 1, 8, 200), the 1D paper error,
c0(r), constants (K2 = 0.320195, β6 = 0.1738, β8 = 0.1298), balanced plane C_η, Mora–Castin equation of state,
realistic sizing (na² = 1e-4, a = 0.0173ξ), projected mean field and Bogoliubov, diffusion Monte Carlo
(Pilati et al.), cylinder physics. It also has a Python snippet that solves Lieb–Liniger (Bethe/Yang–Yang).
