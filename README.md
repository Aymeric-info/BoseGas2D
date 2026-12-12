# BoseGas2D

Workspace for computing the ground state of the 2D Bose gas with contact repulsion. Each 2D algorithm we test lives in its own git repository, included here as a **git submodule**. This repository holds what they share: the design notes (`docs/`), the notebooks that compare the algorithms (`notebooks/`), and the exact version of each algorithm they were run with.

## Layout

```
.
├── docs/            design notes: conventions, regularisation, MPO, roadmap, reference values
├── notebooks/       studies: analyses, figures, comparisons between algorithms
├── runs/            run ledger and small result files
├── wMixedBasisMPS/  submodule: mixed basis MPS (wavelets in x, plane waves in y)
├── wMPS/            submodule: 1D wavelet MPS package (Julia, MPSKit)
└── wPEPS/           submodule: PEPS
```

| folder | algorithm | repository | status |
|---|---|---|---|
| `wMPS/` | 1D wavelet MPS (Lieb-Liniger), base for the mixed basis | [mollykaplan/wMPS](https://github.com/mollykaplan/wMPS) | external, used as is |
| `wMixedBasisMPS/` | mixed basis MPS: wavelets in x, plane waves in y, on a cylinder | [Aymeric-info/wMixedBasisMPS](https://github.com/Aymeric-info/wMixedBasisMPS) | roadmap E0–E9 implemented and tested; first runs of the interacting gas |
| `wPEPS/` | PEPS | [Aymeric-info/wPEPS](https://github.com/Aymeric-info/wPEPS) | started |

Start with [`docs/00_README.md`](docs/00_README.md): it gives the goal, the three rules that shape the code, and the role of each note.

## Getting started

Clone with all the submodules:

```bash
git clone --recurse-submodules <url-of-this-repo>
```

If the clone was made without `--recurse-submodules`:

```bash
git submodule update --init --recursive
```

Julia packages: each algorithm has its own `Project.toml`. See its README for installation (wMPS needs the `dense-blas` branch of MPSKit).

## Day-to-day workflow

**Sync with another machine:**

```bash
git pull --recurse-submodules
```

**Change an algorithm**: this takes two commits, one in the submodule and one here.

```bash
cd wPEPS                      # inside the submodule
git switch main               # submodules are checked out on a detached HEAD
# ... edit, test ...
git commit -am "..." && git push

cd ..                         # back to the workspace
git add wPEPS                 # record the new version of the submodule
git commit -m "Bump wPEPS" && git push
```

If the workspace commit is pushed without the submodule commit, the other machines cannot find that version. To push both at once from the workspace:

```bash
git push --recurse-submodules=on-demand
```

**Update a submodule to the latest version of its remote:**

```bash
git submodule update --remote wMPS
git add wMPS && git commit -m "Bump wMPS"
```

## Adding an algorithm

1. Create its repository on GitHub (it can be empty).
2. Add it here and commit:

   ```bash
   git submodule add https://github.com/<user>/<repo>.git <folder>
   git commit -m "Add <folder> submodule"
   ```

3. Add a line to the table above.

`wMPS` points to the upstream repository, which we cannot push to. To change it, fork it, then point the submodule to the fork:

```bash
git submodule set-url wMPS https://github.com/<user>/wMPS.git
git submodule sync
```

## Conventions

- Every study (notebooks, their run scripts, figures) goes in `notebooks/`, even when it uses a single algorithm: the algorithm repositories hold code, tests and short examples only. Run outputs go to `runs/`.
- Log every run with all its parameters (see [`docs/00_README.md`](docs/00_README.md), "Working principles").
- `Manifest.toml` files are not committed. Versions are pinned by each `Project.toml` and its `[compat]` section.
