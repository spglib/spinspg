# Development memo

## Installation

```shell
git clone git@github.com:spglib/spinspg.git
cd spinspg
conda create -y -n spinspg python=3.11 pip
conda activate spinspg
pip install -e ".[dev,docs]"
pre-commit install
```

## Symmetry-search performance

Run the public README rutile example with changing spin frames:

```shell
uv run python scripts/benchmark_spin_symmetry.py \
  --output .cache/spin-symmetry.json --profile-dir .cache/spin-symmetry-profiles
```

The script limits BLAS threads before importing NumPy, times one representative
search, and reports the median of five unprofiled 256-frame passes. It also times
256 distinct cells obtained by uniformly scaling the rutile lattice. Both
workloads call `get_spin_symmetry` for each frame, including geometry preparation.
Optional cProfile passes run after the unprofiled measurements. Use
`--backend spglib` to compare the optional spglib backend with the moyopy default.

The retained changes use indexed permutation composition, species-grouped site
candidates, exact integer-rotation identity checks, batched rotation-integrality
checks, and reuse of the transformed axis in collinear comparisons with
`np.allclose`. Batching distances over candidate sites was also measured, but made
site matching slower on this example; the scalar Cartesian norm was retained.

The rutile operation oracle and analytic FCC operation sets cover both backends,
all four spin-only groups, and nonprimitive cells. Boundary tests preserve strict
Cartesian site matching and both absolute and relative spin tolerances.

## Preview and build the documentation

```shell
uv run --locked --extra docs zensical serve
```

Open <http://localhost:8000/> to preview edits. To build the site in `site/`, run
`uv run --locked --extra docs zensical build --clean --strict`.

## Release

On pushes to `main`, tagpr opens or updates a release pull request. The default
version bump is a patch. Apply `tagpr:minor` or `tagpr:major` to the release PR
to select a larger bump. Review the entry that tagpr adds to the
[changelog](changelog.md). The release workflow and tagpr use the categories in
`.github/release.yaml`, including `Renovate` for PRs labeled `renovate`.
A maintainer with write access must
approve CI runs on the bot's PR. Merge the release PR when CI passes.

After the merge, tagpr pushes the corresponding `vX.Y.Z` tag.
`setuptools-scm` derives the package version from that tag. **Prepare release**
starts the existing package publication and GitHub Release workflows on the
tag. If either workflow fails, rerun the failed job on that tag.
