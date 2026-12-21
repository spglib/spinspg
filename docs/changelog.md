# Change Log

## [v0.5.1](https://github.com/spglib/spinspg/compare/v0.5.0...v0.5.1) - 2026-12-21

### Renovate
- chore(deps): lock file maintenance by @renovate[bot] in https://github.com/spglib/spinspg/pull/58
- chore(deps): update ci and devdependencies by @renovate[bot] in https://github.com/spglib/spinspg/pull/61
- chore(deps): lock file maintenance by @renovate[bot] in https://github.com/spglib/spinspg/pull/62
- chore(deps): update ci and devdependencies by @renovate[bot] in https://github.com/spglib/spinspg/pull/64
### Other changes
- ci: attest PyPI uploads by @lan496 in https://github.com/spglib/spinspg/pull/60
- fix: unblock Renovate lockfile automerge by @lan496 in https://github.com/spglib/spinspg/pull/63
- ci: add gate jobs for required status checks by @lan496 in https://github.com/spglib/spinspg/pull/65

## [v0.5.0](https://github.com/spglib/spinspg/compare/v0.4.0...v0.5.0) - 2026-12-03

### Bug fixes

- For coplanar magnetic moments, `SpinOnlyGroup.contain` now rejects a reflection
  through the spin plane followed by a rotation that moves the moments beyond
  tolerance. For example, at `atol=1e-5`, it previously accepted an extra
  rotation of 0.001 radians about the plane normal. The reflection itself still
  belongs to the group. [PR #56](https://github.com/spglib/spinspg/pull/56)

### Other changes

- Spin symmetry searches and point-group identification now use moyopy. This
  change removes the spglib dependency and requires moyopy 0.22.3 or newer
  and spgrep 0.9.0 or newer.
- Remove the `backend` argument from calls to `get_spin_symmetry` and
  `get_symmetry_with_cell`. When running the benchmark, omit `--backend`.
  See [PR #40](https://github.com/spglib/spinspg/pull/40).
- Group Renovate updates in the release notes. [PR #54](https://github.com/spglib/spinspg/pull/54)

## v0.4.0 (3 Dec. 2026)

- Add support for Python 3.14.
- Drop support for Python 3.10.
- Vectorize permutation composition, group site-matching candidates by species,
  batch rotation checks, and reduce overhead in collinear spin comparisons.
- Reject incomplete site permutations instead of allowing unmatched site indices.

### Renovate

- Update dependency fonttools to v4.60.2 [SECURITY] ([#21](https://github.com/spglib/spinspg/pull/21))
- Update dependency msgpack to v1.2.3 [SECURITY] ([#24](https://github.com/spglib/spinspg/pull/24))
- Update dependency virtualenv to v21 [SECURITY] ([#34](https://github.com/spglib/spinspg/pull/34))
- Update dependency idna to v3.15 [SECURITY] ([#23](https://github.com/spglib/spinspg/pull/23))
- Update dependency urllib3 to v2.8.0 [SECURITY] ([#27](https://github.com/spglib/spinspg/pull/27))
- Update dependency soupsieve to v4 [SECURITY] ([#32](https://github.com/spglib/spinspg/pull/32))
- Update dependency pygments to v2.20.0 [SECURITY] ([#25](https://github.com/spglib/spinspg/pull/25))
- Update dependency requests to v2.33.0 [SECURITY] ([#26](https://github.com/spglib/spinspg/pull/26))
- Update dependency certifi to v2026 [SECURITY] ([#28](https://github.com/spglib/spinspg/pull/28))
- Update dependency starlette to v1 [SECURITY] ([#33](https://github.com/spglib/spinspg/pull/33))
- Update dependency virtualenv to v21.14.13 [SECURITY] ([#38](https://github.com/spglib/spinspg/pull/38))
- Migrate Renovate config ([#35](https://github.com/spglib/spinspg/pull/35))
- Update dependency anyio to v4.14.2 [SECURITY] ([#22](https://github.com/spglib/spinspg/pull/22))
- Update dependency setuptools to v84 [SECURITY] ([#31](https://github.com/spglib/spinspg/pull/31))
- Pin dependencies ([#42](https://github.com/spglib/spinspg/pull/42))
- Update dependency filelock to v4.2.1 [SECURITY] ([#29](https://github.com/spglib/spinspg/pull/29))
- Update dependency pillow to v13 [SECURITY] ([#30](https://github.com/spglib/spinspg/pull/30))
- Update softprops/action-gh-release action to v3 ([#50](https://github.com/spglib/spinspg/pull/50))
- Update CI and devDependencies to v6 ([#48](https://github.com/spglib/spinspg/pull/48))
- Update CI and devDependencies to v7 ([#49](https://github.com/spglib/spinspg/pull/49))
- Update astral-sh/setup-uv action to v10 ([#45](https://github.com/spglib/spinspg/pull/45))
- Lock file maintenance ([#51](https://github.com/spglib/spinspg/pull/51))

## v0.3.2 (29 Oct. 2025)

-  Properly compare fractional-coordinate tolerance

## v0.3.1 (29 Oct. 2025)

- Add option to specify `mag_symprec` in `get_spin_symmetry`

## v0.3.0 (28 Oct. 2025)

- Add moyopy backend support for symmetry search

## v0.2.0 (5 Oct. 2025)

- Drop support for Python 3.9
- Fix collinear case with almost-zero magnetic moments
- Eliminate spin rotations from spin-only group


## v0.1.5 (30 Oct. 2024)

- Drop support for Python 3.8
- Fix typo in scripts/generate_spin_point_group_table.py by @janpriessnitz

## v0.1.2 (28 Jul. 2023)

- First release version

## v0.1.1 (20 Feb. 2023)
- Fix spin symmetry search and add table of nontrivial spin point-group types ([#2](https://github.com/spglib/spinspg/pull/2))
    - Tabulate 598 spin point group types
    - Fix eigenvectors for spin-only group search
    - Fix to correctly search complement in nontrivial spin space group search
    - Add note for spin point group and glossary

## v0.1.0 (18 Jan. 2023)
- Add functionality to find spin symmetry operations
    - [`spinspg.get_spin_symmetry`](api/api.md#spinspg.get_spin_symmetry) returns spin symmetry operations from a given spin arrangement
    - [`spinspg.spin.SpinOnlyGroup`](api/api.md#spinspg.spin.SpinOnlyGroup) represents a spin-only group.
