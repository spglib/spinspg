# spinspg
[![testing](https://github.com/spglib/spinspg/actions/workflows/testing.yml/badge.svg)](https://github.com/spglib/spinspg/actions/workflows/testing.yml)
[![License](https://img.shields.io/badge/License-BSD_3--Clause-blue.svg)](https://opensource.org/licenses/BSD-3-Clause)
[![PyPI version](https://badge.fury.io/py/spinspg.svg)](https://badge.fury.io/py/spinspg)
![PyPI - Downloads](https://img.shields.io/pypi/dm/spinspg)

`spinspg` detects spin space groups using moyopy for crystal symmetry.

- Document(latest): <https://spinspg.readthedocs.io/en/latest/>
- GitHub: <https://github.com/spglib/spinspg>
- PyPI: <https://pypi.org/project/spinspg/>

## Features

- Find spin symmetry operations from spin arrangements

## Usage

`spinspg.get_spin_symmetry` returns spin symmetry operations of a given spin arrangement, analogous to Spglib's [`get_magnetic_symmetry`](https://spglib.readthedocs.io/en/stable/api/autodoc/spglib.html#spglib.get_magnetic_symmetry) for magnetic symmetry operations.
For output details, see the [API reference][api-reference].

```python
import numpy as np
from spinspg import get_spin_symmetry

# Antiferromagnetic rutile structure
a = 4.87
c = 3.31
x_4f = 0.695169
lattice = np.diag([a, a, c])
positions = np.array([  # Fractional coordinates
    [0, 0, 0],  # Mn(2a)
    [0.5, 0.5, 0.5],  # Mn(2a)
    [x_4f, x_4f, 0],  # F(4f)
    [-x_4f, -x_4f, 0],  # F(4f)
    [-x_4f + 0.5, x_4f + 0.5, 0.5],  # F(4f)
    [x_4f + 0.5, -x_4f + 0.5, 0.5],  # F(4f)
])
numbers = np.array([0, 0, 1, 1, 1, 1])
magmoms = np.array([  # In Cartesian coordinates
    [0, 0, 2.5],
    [0, 0, -2.5],
    [0, 0, 0],
    [0, 0, 0],
    [0, 0, 0],
    [0, 0, 0],
])

# Find spin symmetry operations
sog, rotations, translations, spin_rotations = get_spin_symmetry(lattice, positions, numbers, magmoms)

print(f"Spin-only group: {sog}")  # COLLINEAR(axis=[0. 0. 1.])

# Some operations have nontrivial spin rotations
idx = next(i for i, rotation in enumerate(spin_rotations) if rotation[2, 2] < 0)
print(f"Rotation ({idx})\n{rotations[idx]}")
print(f"Translation ({idx})\n{translations[idx]}")
print(f"Spin rotation ({idx})\n{spin_rotations[idx]}")  # -> diag([1, 1, -1])
```

## Installation

```shell
pip install spinspg
```

## How to cite spinspg

If you use `spinspg` in your research, please cite the symmetry backend
([moyo](https://doi.org/10.6084/m9.figshare.31081162.v1) by default, or [Spglib](https://spglib.readthedocs.io/en/latest/)
when you select `backend="spglib"`) and the following paper:

```
@article{spinspg,
    author = "Shinohara, Kohei and Togo, Atsushi and Watanabe, Hikaru and Nomoto, Takuya and Tanaka, Isao and Arita, Ryotaro",
    title = "{Algorithm for spin symmetry operation search}",
    journal = "Acta Cryst. A",
    year = "2024",
    volume = "80",
    number = "1",
    pages = "94--103",
    month = "Jan",
    doi = {10.1107/S2053273323009257},
    url = {https://doi.org/10.1107/S2053273323009257},
}

```

## Change log

See the [change log][change-log] for recent changes.

## License

`spinspg` is released under a BSD 3-clause license.

[api-reference]: https://spinspg.readthedocs.io/en/latest/api/api.html
[change-log]: https://spinspg.readthedocs.io/en/latest/changelog.html
