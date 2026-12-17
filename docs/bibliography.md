# Bibliography

References used by the design notes and the code. PDFs and LaTeX sources live outside the repository in
`../knowledge/papers/` (fetch them with `python3 .claude/skills/papers/scripts/arxiv.py get|src <id>`).

| key | reference | what we use from it | cited in |
|---|---|---|---|
| Kaplan2026 | M. Kaplan, A. Tilloy, *Wavelet Matrix Product States for Quantum Fields*, arXiv:2606.23823 | wMPS: D6/D8 scaling-function MPS, refinement circuit, 1D Lieb–Liniger benchmarks | `00`, `wMPS/` |
| Motruk2016 | J. Motruk, M. P. Zaletel, R. S. K. Mong, F. Pollmann, *DMRG on a cylinder in mixed real and momentum space*, arXiv:1512.03318, PRB 93, 155139 (2016) | mixed basis (real space in x, momentum in y), K_y symmetry, complementary operators, performance comparison C9 | `00`, `05`, `06` |
| MoraCastin2009 | C. Mora, Y. Castin, *Ground state energy of the two-dimensional weakly interacting Bose gas: first correction beyond Bogoliubov theory*, arXiv:0901.2943, PRL 102, 180404 (2009) | 2D equation of state at T = 0, constant K2 (comparison C6) | `03`, `06`, `07` |
| Pilati2005 | S. Pilati, J. Boronat, J. Casulleras, S. Giorgini, *Quantum Monte Carlo simulation of a two-dimensional Bose gas*, arXiv:cond-mat/0411049 | diffusion Monte Carlo E/N (comparison C7) | `06`, `07` |
| Karanikolaou2021 | T. D. Karanikolaou, P. Emonts, A. Tilloy, *Gaussian continuous tensor network states for simple bosonic field theories*, arXiv:2006.13143, PRR 3, 023059 (2021) | the quadratic model H = ∫∇ψ†∇ψ + µψ†ψ + λ(ψψ + ψ†ψ†) in d = 1, 2: exact energy density and two-point function, logarithmic divergence −λ² ln Λ²/(4π) in d = 2 (their Sec. 2) | `06`, `07`, `wMixedBasisMPS/src/toy.jl` |
| LiebYngvason2001 | E. H. Lieb, J. Yngvason, *The ground state energy of a dilute two-dimensional Bose gas*, arXiv:math-ph/0002014, J. Stat. Phys. 103, 509 (2001) | rigorous leading order E/N = 4πn/\|ln na²\| (ħ = 2m = 1) for positive short-range potentials | `model_note/` |
| Fournais2022 | S. Fournais, T. Girardot, L. Junge, L. Morin, M. Olivieri, *The ground state energy of a two-dimensional Bose gas*, arXiv:2206.11100 | rigorous second order e = 4πn²Y[1 − Y\|ln Y\| + (2γ + ½ + ln π)Y], the fixed-n formula of `07` | `07`, `model_note/` |
| HammerSon2004 | H.-W. Hammer, D. T. Son, *Universal properties of two-dimensional boson droplets*, arXiv:cond-mat/0405206, PRL 93, 250408 (2004) | N-body bound states of the 2D zero-range interaction: why the strict zero-range limit at fixed a is not the repulsive gas | `model_note/` |

<details><summary>BibTeX</summary>

```bibtex
@article{Kaplan2026,
  title = {Wavelet Matrix Product States for Quantum Fields},
  author = {Molly Kaplan and Antoine Tilloy},
  year = {2026},
  eprint = {2606.23823},
  archivePrefix = {arXiv},
}

@article{Motruk2016,
  title = {Density matrix renormalization group on a cylinder in mixed real and momentum space},
  author = {Johannes Motruk and Michael P. Zaletel and Roger S. K. Mong and Frank Pollmann},
  year = {2016},
  eprint = {1512.03318},
  archivePrefix = {arXiv},
  doi = {10.1103/PhysRevB.93.155139},
  journal = {Phys. Rev. B 93, 155139 (2016)},
}

@article{MoraCastin2009,
  title = {Ground state energy of the two-dimensional weakly interacting Bose gas: First correction beyond Bogoliubov theory},
  author = {Christophe Mora and Yvan Castin},
  year = {2009},
  eprint = {0901.2943},
  archivePrefix = {arXiv},
  journal = {Phys. Rev. Lett. 102, 180404 (2009)},
}

@article{Pilati2005,
  title = {Quantum Monte Carlo simulation of a two-dimensional Bose gas},
  author = {S. Pilati and J. Boronat and J. Casulleras and S. Giorgini},
  year = {2004},
  eprint = {cond-mat/0411049},
  archivePrefix = {arXiv},
}

@article{Karanikolaou2021,
  title = {Gaussian continuous tensor network states for simple bosonic field theories},
  author = {Teresa D. Karanikolaou and Patrick Emonts and Antoine Tilloy},
  year = {2021},
  eprint = {2006.13143},
  archivePrefix = {arXiv},
  doi = {10.1103/PhysRevResearch.3.023059},
  journal = {Phys. Rev. Research 3, 023059 (2021)},
}

@article{LiebYngvason2001,
  title = {The Ground State Energy of a Dilute Two-dimensional Bose Gas},
  author = {Elliott H. Lieb and Jakob Yngvason},
  year = {2001},
  eprint = {math-ph/0002014},
  archivePrefix = {arXiv},
  journal = {J. Stat. Phys. 103, 509 (2001)},
}

@article{Fournais2022,
  title = {The Ground State Energy of a Two-Dimensional Bose Gas},
  author = {S. Fournais and T. Girardot and L. Junge and L. Morin and M. Olivieri},
  year = {2022},
  eprint = {2206.11100},
  archivePrefix = {arXiv},
}

@article{HammerSon2004,
  title = {Universal Properties of Two-Dimensional Boson Droplets},
  author = {H.-W. Hammer and D. T. Son},
  year = {2004},
  eprint = {cond-mat/0405206},
  archivePrefix = {arXiv},
  journal = {Phys. Rev. Lett. 93, 250408 (2004)},
}
```
</details>
