# Spin-only symmetry property tests

This standalone Rust crate uses Ephyra to generate cases for the spinspg Python
API. It exercises three properties of Cartesian magnetic moments.

- Rotating the moments preserves their collinear, coplanar, or noncoplanar classification. Zero moments stay nonmagnetic.
- An orthogonal operation belongs to the spin-only group if it fixes every moment within tolerance.
- When an orthogonal map produces the target moments, the Procrustes fit is orthogonal and reproduces the targets, including for rank-deficient inputs.

A fourth property samples rotations up to 100 milliradians from the mirror of
a coplanar arrangement. Before the membership fix, seed 41 failed at iteration
16. Ephyra shrank the case to a 1-milliradian rotation. The corresponding
unit-moment displacement is about 100 times the tolerance of `1e-5`. The
minimal regression also runs in the ordinary Python suite.

## Run

From the spinspg root:

```sh
uv sync --locked --extra testing
cd tests/ephyra
EPHYRA_SEED=41 cargo test --locked
```

To replay the original failure on an affected installation, set `PYTHON` to that
environment's absolute interpreter path and run:

```sh
EPHYRA_REPLAY=41:16 cargo test --locked coplanar_mirror_neighborhood -- --nocapture
```

The default interpreter is the repository's `.venv/bin/python`. With the
Ephyra CLI installed, `ephyra check` verifies the input generators. To collect
line coverage inside Python, set `SPINSPG_COVERAGE_FILE` to a writable path and
append `-- --test-threads=1` to the Cargo command.
