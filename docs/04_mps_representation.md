# How the state is represented

## Chain layout
- One MPS site per mode (n, k). The unit cell is one slice of W = 2M+1 sites (all k at the same position n).
- Order inside a slice: (0, +1, −1, +2, −2, …), i.e. slot(0) = 0, slot(k > 0) = 2k−1, slot(k < 0) = 2|k|, and chain position p = W·n + slot(k).
- Why this order: depletion creates (k, −k) pairs, which stay adjacent. At Gaussian level only splitting a pair costs entropy (≤ 0.1). Growing M then just appends two sites at the end of each slice, which is an exact embedding.
- x-hopping links sites W apart (same k). Merging k and −k into one site is not worth it (d²).

## Symmetry (default)
- **Impose K_y only**, with U(1) particle number broken. Use `U1Irrep` for K_y: site k carries charge m·k for occupation m. Site k = 0 is neutral, which is compatible with ⟨a_{n,0}⟩ ≠ 0 and puts no filling constraint on the cell.
  - Physical spaces: `Vect[U1Irrep](m*k => 1 for m in 0:d_k-1)` for k ≠ 0, `Vect[U1Irrep](0 => d_0)` for k = 0, so the cell has heterogeneous physical spaces.
- Why break U(1): the Luttinger parameter of the quasi-1D phase mode is K = πL_y√(n/c) = (π/√2)(L_y/ξ)/c ≫ 1 (K = 35 at c = 0.5, L_y = 8ξ). A finite-χ MPS then breaks U(1), with an order parameter that only drifts as ξ_χ^{−1/4K}. An N-conserving MPS pays the tower-of-states entropy ~½ ln K and needs an integer charge per cell. Literature on 1D Bose–Hubbard superfluids reports ~10× better energies at fixed χ without U(1).
- Keep an (N, K_y) variant (product of two U(1)) for tests: M = 0 checks and the two-particle test E6. Do not hard-wire U(1) breaking, since some later targets need N conservation.
- **Real tensors (Float64).** H is real. Real tensors fix the condensate phase and remove a flat direction of the optimisation. wMPS defaults to ComplexF64, and its refinement circuit builds ComplexF64 tensors, so convert.

## Virtual spaces and initial state
- VUMPS does not create sectors. Start from a wide charge range (e.g. −2M..2M) and grow it with expansion (see `08`). Check that no tensor is identically zero because of incompatible sectors.
- The sectors differ from bond to bond inside a slice. On the bond between the sites +k and −k the left part holds one member of the pair, so the charges are shifted towards +k and each sector mixes several K_A: at M = 1 the toy model ends with (0 ⇒ 9, ±1 ⇒ 6 and 8, ±2 ⇒ 2 and 3) between slices but (0 ⇒ 8, +1 ⇒ 9, −1 ⇒ 3, +2 ⇒ 5, −2 ⇒ 1, +3 ⇒ 2) inside the pair. A hand-made space, the same on every bond, nevertheless reaches the same energy error at equal χ within a factor 2 (**verified** at M = 1, χ = 14, 23, 38, `notebooks/toy_model`); starting small and letting `OptimalExpand` place the states is a convenience there, to be re-tested at larger M.
- A sensible prior for sector weights is the Gaussian P(K_A) (`07`): K_A = 0 holds > 90 % of the weight up to L_y = 16ξ, symmetric in ±K_A.
- Never start from the exact vacuum: H conserves N, so the vacuum is a stationary point. Start from a random state or a product of coherent states.

## Local dimensions
- The k = 0 site holds about n L_y Δx bosons: 0.2 to 3 in the target regime. Sites k ≠ 0 are nearly empty (occupation ≤ 0.09).
- Reference choice: d_0 = 8, d_{k≠0} = 4, to be confirmed by ablation A6.

## Shifted Fock basis for k = 0 (optional, step E8)
Useful when n L_y Δx ≳ 5 (weak coupling, c ≲ 0.5). In the target regime it brings little, and α → 0 recovers the 1D method continuously.
- a_{n,0} = α + b_{n,0}, with the same α on every slice. The MPS then only carries the fluctuations.
- **Must:** build local operators as (a_t† + ᾱ)^p (a_t + α)^q with creators on the left, a_t being the truncated matrix. This is exact on the truncated space and keeps the method variational. Known trap: building n(n−1) from the truncated number matrix underestimates the repulsion and gives an energy below the converged value. An anomalously low energy is an alarm. Implemented as the keyword `α` of `bose_cylinder` (`local_operators`); a coherent state written in the two bases has the same energy and observables to 1e-10 (`test_shifted.jl`).
- The MPO rank is unchanged (on-site unitary conjugation), but the MPO no longer conserves N; ΔN is then only a construction label.
- (χ, d) = (1, 1) at α² = µL_yΔx/2c is exactly Gross–Pitaevskii: E/A = −µ²/4c.
- Do not freeze α at its GP value, which is off by a factor ~2.4 in n. Recentre self-consistently, α ← α + ⟨b_{n,0}⟩ (Anderson/DIIS acceleration is standard practice in shifted-basis VMPS). Under x-refinement, α → α/√2 exactly.
- A possible next step is to rotate to the eigenbasis of the single-site density matrix (d_0 from 9–19 down to 6–9). This is an estimate.

## Entanglement budget (Gaussian estimate, never checked by an MPS)
S ≈ 0.05 L_y/ξ + (1/6) ln(ξ_χ/L_y) across a cut between slices, independent of c at this order. The first term comes from the gapped k ≠ 0 modes, the second from the gapless phase mode (c_CFT = 1). This gives χ ∝ e^{0.22 L_y/ξ}. Feasible: L_y ≈ 10ξ with χ ≤ 1000 without symmetry; 16ξ comfortably and 22ξ at the edge with K_y blocks, whose largest block is 10–20× smaller than χ.

Cost of one effective-Hamiltonian application ~ Σ_sites χ³ D_MPO d, without blocks:

| (M, χ) | (1, 100) | (2, 200) | (3, 400) | (4, 800) |
|---|---|---|---|---|
| operations per application | 4e9 | 8e10 | 1.2e12 | 1.6e13 |
| environment memory | 0.07 GiB | 0.8 GiB | 6.6 GiB | 44 GiB |

K_y blocks divide time by n_eff² and memory by n_eff, with n_eff between 3 and 2M+1 (to be measured). A VUMPS iteration needs a few tens of applications.

## Moving between truncations
- **grow_M:** add sites k = ±(M+1) in the vacuum at the end of each slice. This is an exact embedding; recalibrate c, then reoptimise. Implemented as `grow_modes`: the energy at fixed bare coupling is conserved to 1e-11 (`test_transitions.jl`). The new sites start with the virtual space of the cut between slices, and **the optimisation cannot open the new K_y sectors by itself**: a two-site expansion opens the bond inside the new pair (+k, −k) only, because a boson of mode k ≠ 0 cannot hop to the next slice through neutral bonds, and the state then converges to the ground state without the new modes at the new coupling (Ω/A = −0.176 instead of −0.199 at L_y = 2ξ, M = 2, with ⟨a†_{±1}a_{±1}⟩ = 2e-5 instead of 3e-3; three rounds of expansion change nothing). `seed_sectors` adds a few states of each new momentum to every bond with a noise of 1e-3, after which the path M = 0 → refine_x → M = 1 → M = 2 reaches the energy of the direct optimisation to 1.4e-4 in a third of its time (`07` "Measured").
- **refine_x:** the 1D circuit `MPSrefine` (D6 only) acts on every transverse mode separately: a wavelet mode in the vacuum next to every site, then three layers of two-mode rotations, between the scaling and the wavelet mode of a slice (layers 1 and 3) or between the wavelet mode of a slice and the scaling mode of the next one (layer 2). At M ≥ 1 two sites of the same k are W = 2M+1 apart in the chain, so between the layers the sites are sorted by transpositions of neighbours: 5W(W−1)/2 per slice (15 at M = 1, 50 at M = 2). Implemented for any M and any symmetry (`refine_x`, real tensors, K_y kept: rotations and transpositions conserve it). Each two-site gate is split on the Schmidt values with the bond matrix of the canonical form, and the second tensor is U†θ, which needs no inverse (Hastings' trick); the bonds inside the circuit hold up to `work` = 4χ states.
  - The circuit is an exact embedding: the refined state, which has two slices per cell, has the energy of the original one at the same bare coupling, to 1e-14 at M = 0 and 1e-12 at M = 1 once all its Schmidt values are kept (random states with ≤ 1 boson per mode on d = 5 Fock states, **verified**, `test_transitions.jl`), and to 4e-8 and 3e-9 for the ground states at L_y = 2ξ, M = 1 refined from ξ/2 and ξ/4 with (d_0, d_k) = (6, 3) and 4χ = 96 states (`07` "Measured").
  - Writing it back with one slice per cell, as wMPS does, is a projection: a state invariant by Δx is not invariant by Δx/2. With the recalibrated coupling the projected state starts 1.6 % (ξ/2 → ξ/4) and 0.7 % (ξ/4 → ξ/8) above the optimum of the finer resolution, and L-BFGS alone takes it there: at the finer resolutions VUMPS is the wrong first stage (`08`).
  - It costs seconds (1.3 s at M = 1, χ = 24 once compiled) and it is what makes Δx = ξ/8 reachable on a desktop at M = 1. It also repairs a poor distribution of the K_y sectors, since the cut back to χ is made on Schmidt values (`08`, "Sectors").
  - Refining at small M and growing M afterwards remains the cheapest order (the circuit is ∝ W², the optimisation at fine Δx is the expensive part).
- The layers pile bosons up: from at most one per mode, up to 2 after the second layer and 4 after the third. The Fock truncation is the only part of the circuit that is not exact: enlarge d temporarily if the state is not dilute.
- In 1D, refinement only pays at r ≳ 4; below that, direct optimisation is faster.
