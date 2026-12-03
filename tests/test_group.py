import sys

import numpy as np
import pytest
from spglib import get_magnetic_symmetry

from spinspg.core import get_spin_symmetry
from spinspg.group import (
    SYMMETRY_FINDER_BACKEND,
    get_primitive_spin_symmetry,
    get_symmetry_with_cell,
    purify_spin_rotation,
)
from spinspg.spin import SpinOnlyGroup, SpinOnlyGroupType
from spinspg.utils import NDArrayFloat


@pytest.mark.parametrize("backend", ["spglib", "moyopy"])
def test_get_symmetry_with_cell(fcc, backend: SYMMETRY_FINDER_BACKEND):
    lattice, positions, numbers, _ = fcc
    symmetry = get_symmetry_with_cell(lattice, positions, numbers, 1e-5, -1, backend=backend)
    assert symmetry.prim_rotations.shape == (48, 3, 3)
    assert symmetry.prim_centerings.shape == (4, 3)


def test_distorted_primitive_basis_reconstructs_input_cell(fcc):
    lattice, positions, numbers, _ = fcc
    lattice = lattice.copy()
    lattice[1, 0] += 1e-5
    symmetry = get_symmetry_with_cell(lattice, positions, numbers, 1e-3, -1)
    assert len(symmetry.prim_rotations) == 48
    np.testing.assert_allclose(
        symmetry.transformation.T @ symmetry.prim_lattice, lattice, atol=1e-12
    )


def test_missing_optional_spglib(fcc, monkeypatch):
    lattice, positions, numbers, moments = fcc
    monkeypatch.setitem(sys.modules, "spglib", None)
    get_spin_symmetry(lattice, positions, numbers, moments)
    with pytest.raises(ImportError, match=r"spinspg\[spglib\]"):
        get_spin_symmetry(lattice, positions, numbers, moments, backend="spglib")


def test_broken_spglib_import_preserves_missing_dependency(fcc, tmp_path, monkeypatch):
    (tmp_path / "spglib.py").write_text("import missing_spglib_extension\n")
    monkeypatch.syspath_prepend(tmp_path)
    monkeypatch.delitem(sys.modules, "spglib", raising=False)
    with pytest.raises(ModuleNotFoundError) as exc:
        get_spin_symmetry(*fcc, backend="spglib")
    assert exc.value.name == "missing_spglib_extension"


@pytest.mark.parametrize("backend", ["spglib", "moyopy"])
def test_spin_space_group_fcc(fcc, backend: SYMMETRY_FINDER_BACKEND):
    lattice, positions, numbers, magmoms = fcc
    symprec = 1e-5
    ns = get_symmetry_with_cell(lattice, positions, numbers, symprec, -1, backend=backend)
    ssg = get_primitive_spin_symmetry(ns, magmoms, symprec)

    assert ssg.spin_only_group.spin_only_group_type == SpinOnlyGroupType.COPLANAR
    assert len(ssg.spin_translation_coset) == 2


@pytest.mark.parametrize("backend", ["spglib", "moyopy"])
def test_spin_space_group_kagome(layer_triangular_kagome, backend: SYMMETRY_FINDER_BACKEND):
    lattice, positions, numbers, magmoms = layer_triangular_kagome
    symprec = 1e-5
    ns = get_symmetry_with_cell(lattice, positions, numbers, symprec, -1, backend=backend)
    ssg = get_primitive_spin_symmetry(ns, magmoms, symprec)

    assert ssg.spin_only_group.spin_only_group_type == SpinOnlyGroupType.COPLANAR
    assert len(ssg.spin_translation_coset) == 1

    kernel_pointgroup = []
    for ops in ssg.nontrivial_coset:
        if np.allclose(ops.spin_rotation, np.eye(3)):
            kernel_pointgroup.append(ops.rotation)
    assert len(kernel_pointgroup) == 4  # 2/m
    assert len(ssg.nontrivial_coset) == 24  # 6/mmm


@pytest.mark.parametrize("backend", ["spglib", "moyopy"])
def test_spin_space_group_rutile(rutile, backend: SYMMETRY_FINDER_BACKEND):
    lattice, positions, numbers, magmoms = rutile
    symprec = 1e-5
    ns = get_symmetry_with_cell(lattice, positions, numbers, symprec, -1, backend=backend)
    ssg = get_primitive_spin_symmetry(ns, magmoms, symprec)

    assert ssg.spin_only_group.spin_only_group_type == SpinOnlyGroupType.COLLINEAR
    assert ssg.spin_only_group.axis is not None
    assert np.allclose(np.cross(ssg.spin_only_group.axis, [0, 0, 1]), 0)
    assert len(ssg.spin_translation_coset) == 1
    assert len(ssg.prim_centerings) == 1
    assert np.isclose(np.linalg.det(ssg.transformation), 1)

    kernel_pointgroup = []
    for ops in ssg.nontrivial_coset:
        if np.allclose(ops.spin_rotation, np.eye(3)):
            kernel_pointgroup.append(ops.rotation)

    assert len(ssg.nontrivial_coset) == 16  # 4/mmm
    assert len(kernel_pointgroup) == 8  # 4/m


@pytest.mark.parametrize(
    "testcase,spin_only_group_type,axis",
    [
        ("Cr_in_Cr2O3", SpinOnlyGroupType.COLLINEAR, [1, 0, 0]),
        ("Pr_in_PrScSb", SpinOnlyGroupType.COLLINEAR, [0, 0, 1]),
        ("Mn_in_Mn3ReO6", SpinOnlyGroupType.COPLANAR, [0, 0, 1]),
        ("Ni_in_NiTa2O6", SpinOnlyGroupType.COLLINEAR, [1, -1, 0]),
    ],
)
@pytest.mark.parametrize("backend", ["spglib", "moyopy"])
def test_spin_space_groups(
    request, testcase, spin_only_group_type, axis, backend: SYMMETRY_FINDER_BACKEND
):
    lattice, positions, numbers, magmoms = request.getfixturevalue(testcase)
    symprec = 1e-5
    ns = get_symmetry_with_cell(lattice, positions, numbers, symprec, -1, backend=backend)
    ssg = get_primitive_spin_symmetry(ns, magmoms, symprec)

    assert ssg.spin_only_group.spin_only_group_type == spin_only_group_type
    assert ssg.spin_only_group.axis is not None
    assert np.allclose(np.cross(ssg.spin_only_group.axis, axis), 0)

    num_sym = (
        len(ssg.nontrivial_coset)
        * len(ssg.spin_translation_coset)
        * np.around(np.abs(np.linalg.det(ssg.transformation))).astype(int)
    )
    mag_symmetry = get_magnetic_symmetry((lattice, positions, numbers, magmoms), symprec=symprec)
    assert mag_symmetry is not None
    assert num_sym >= len(mag_symmetry["rotations"])


@pytest.mark.parametrize("mag_symprec", [1e-5, None])
@pytest.mark.parametrize("backend", ["spglib", "moyopy"])
def test_get_spin_symmetry(rutile, mag_symprec: float | None, backend: SYMMETRY_FINDER_BACKEND):
    lattice, positions, numbers, magmoms = rutile
    sog, rotations, translations, spin_rotations = get_spin_symmetry(
        lattice, positions, numbers, magmoms, mag_symprec=mag_symprec, backend=backend
    )

    assert sog.spin_only_group_type == SpinOnlyGroupType.COLLINEAR
    assert sog.axis is not None
    assert np.allclose(np.cross(sog.axis, [0, 0, 1]), 0)  # parallel to [0, 0, 1]

    identity = np.eye(3)
    mz = np.diag([1, 1, -1])
    expects = [
        (
            # (1) x, y, z; 1
            [[1, 0, 0], [0, 1, 0], [0, 0, 1]],
            [0, 0, 0],
            identity,
        ),
        (
            # (2) -x, -y, z; 1
            [[-1, 0, 0], [0, -1, 0], [0, 0, 1]],
            [0, 0, 0],
            identity,
        ),
        (
            # (3) -y + 1/2, x + 1/2, z + 1/2; mz
            [[0, -1, 0], [1, 0, 0], [0, 0, 1]],
            [0.5, 0.5, 0.5],
            mz,
        ),
        (
            # (4) y + 1/2, -x + 1/2, z + 1/2; mz
            [[0, 1, 0], [-1, 0, 0], [0, 0, 1]],
            [0.5, 0.5, 0.5],
            mz,
        ),
        (
            # (5) -x + 1/2, y + 1/2, -z + 1/2; mz
            [[-1, 0, 0], [0, 1, 0], [0, 0, -1]],
            [0.5, 0.5, 0.5],
            mz,
        ),
        (
            # (6) x + 1/2, -y + 1/2, -z + 1/2; mz
            [[1, 0, 0], [0, -1, 0], [0, 0, -1]],
            [0.5, 0.5, 0.5],
            mz,
        ),
        (
            # (7) y, x, -z; 1
            [[0, 1, 0], [1, 0, 0], [0, 0, -1]],
            [0, 0, 0],
            identity,
        ),
        (
            # (8) -y, -x, -z; 1
            [[0, -1, 0], [-1, 0, 0], [0, 0, -1]],
            [0, 0, 0],
            identity,
        ),
        (
            # (9) -x, -y, -z; 1
            [[-1, 0, 0], [0, -1, 0], [0, 0, -1]],
            [0, 0, 0],
            identity,
        ),
        (
            # (10) x, y, -z; 1
            [[1, 0, 0], [0, 1, 0], [0, 0, -1]],
            [0, 0, 0],
            identity,
        ),
        (
            # (11) y + 1/2, -x + 1/2, -z + 1/2; mz
            [[0, 1, 0], [-1, 0, 0], [0, 0, -1]],
            [0.5, 0.5, 0.5],
            mz,
        ),
        (
            # (12) -y + 1/2, x + 1/2, -z + 1/2; mz
            [[0, -1, 0], [1, 0, 0], [0, 0, -1]],
            [0.5, 0.5, 0.5],
            mz,
        ),
        (
            # (13) x + 1/2, -y + 1/2, z + 1/2; mz
            [[1, 0, 0], [0, -1, 0], [0, 0, 1]],
            [0.5, 0.5, 0.5],
            mz,
        ),
        (
            # (14) -x + 1/2, y + 1/2, z + 1/2; mz
            [[-1, 0, 0], [0, 1, 0], [0, 0, 1]],
            [0.5, 0.5, 0.5],
            mz,
        ),
        (
            # (15) -y, -x, z; 1
            [[0, -1, 0], [-1, 0, 0], [0, 0, 1]],
            [0, 0, 0],
            identity,
        ),
        (
            # (16) y, x, z; 1
            [[0, 1, 0], [1, 0, 0], [0, 0, 1]],
            [0, 0, 0],
            identity,
        ),
    ]

    found = [False for _ in expects]
    assert len(rotations) == len(expects)
    for rot, trans, srot in zip(rotations, translations, spin_rotations):
        for i in range(len(expects)):
            if (not found[i]) and np.allclose(rot, expects[i][0]):
                diff = trans - expects[i][1]
                diff -= np.rint(diff)
                assert np.allclose(diff, 0)
                assert np.allclose(srot, expects[i][2])
                found[i] = True

    assert all(found)


@pytest.mark.parametrize(
    "W,spin_only_group,expect",
    [
        (np.diag([1, -1, -1]), SpinOnlyGroup.nonmagnetic(), np.eye(3)),
        (
            np.array(
                [
                    [0, -1, 0],
                    [1, 0, 0],
                    [0, 0, 1],
                ]
            ),  # rotation by 90 degree around spin axis
            SpinOnlyGroup.collinear(np.array([0, 0, 1])),
            np.eye(3),
        ),
        (
            np.array(
                [
                    [0, -1, 0],
                    [1, 0, 0],
                    [0, 0, -1],
                ]
            ),  # rotorotation by 90 degree around spin axis
            SpinOnlyGroup.collinear(np.array([0, 0, 1])),
            np.diag([1, 1, -1]),
        ),
        (
            np.diag([1, 1, -1]),  # mirror perpendicular to spin axis
            SpinOnlyGroup.coplanar(np.array([0, 0, 1])),
            np.eye(3),
        ),
        (
            np.diag([1, -1, -1]),  # mirror perpendicular to spin axis
            SpinOnlyGroup.coplanar(np.array([0, 0, 1])),
            np.diag([1, -1, -1]),
        ),
        (
            np.diag([-1, -1, -1]),
            SpinOnlyGroup.noncoplanar(),
            np.diag([-1, -1, -1]),
        ),
    ],
)
def test_purify_spin_rotation(
    W: NDArrayFloat, spin_only_group: SpinOnlyGroup, expect: NDArrayFloat
):
    actual = purify_spin_rotation(W, spin_only_group)
    assert np.allclose(actual, expect)


@pytest.mark.parametrize("axis", [np.array([1.0, 0, 0]), np.array([1.0, 2, 3]) / np.sqrt(14)])
@pytest.mark.parametrize("sign", [-1, 1])
@pytest.mark.parametrize("factor", [0.99, 1.01])
def test_purify_collinear_tolerance(axis, sign, factor):
    atol = 1e-5
    mapped = sign * axis.copy()
    mapped[1] += factor * (atol + 1e-5 * abs(axis[1]))
    rotation = np.outer(mapped, axis)
    sog = SpinOnlyGroup.collinear(axis)
    # Pin both the absolute and relative parts of the original allclose check.
    if np.allclose(rotation @ axis, axis, atol=atol):
        expected = np.eye(3)
    elif np.allclose(rotation @ axis, -axis, atol=atol):
        expected = np.eye(3) - 2 * np.outer(axis, axis)
    else:
        expected = rotation
    np.testing.assert_array_equal(purify_spin_rotation(rotation, sog, atol), expected)
