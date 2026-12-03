"""Independent checks on unit moments and orthogonal transformations."""

import os
import sys

import numpy as np

from spinspg.spin import SpinOnlyGroupType, get_spin_only_group, solve_procrustes


def rotation_z(theta):
    c, s = np.cos(theta), np.sin(theta)
    return np.array([[c, -s, 0], [s, c, 0], [0, 0, 1]])


def check(property_name, rank, angle):
    tolerance = 1e-5
    # Each row is a Cartesian magnetic moment. Zero unused rows keep three sites.
    moments = np.diag([float(i < rank) for i in range(3)])
    theta = angle / 1000 if property_name == "near_mirror" else np.deg2rad(angle)
    transform = rotation_z(theta)
    reflection = np.diag([1.0, 1.0, -1.0])
    if property_name == "rank":
        # A cyclic change of axes also tilts the plane out of xy.
        moments = moments @ transform.T @ np.roll(np.eye(3), 1, axis=0)
        expected = (
            SpinOnlyGroupType.NONMAGNETIC,
            SpinOnlyGroupType.COLLINEAR,
            SpinOnlyGroupType.COPLANAR,
            SpinOnlyGroupType.NONCOPLANAR,
        )
        assert get_spin_only_group(moments, tolerance).spin_only_group_type == expected[rank]
    elif property_name == "fit":
        for operation in (transform, transform @ reflection):
            target = moments @ operation.T
            fit = solve_procrustes(moments, target)
            np.testing.assert_allclose(fit.T @ fit, np.eye(3), atol=1e-12)
            np.testing.assert_allclose(moments @ fit.T, target, atol=1e-12)
    else:
        assert property_name in {"membership", "near_mirror"}
        group = get_spin_only_group(moments, tolerance)
        for operation in (transform, transform @ reflection):
            displacement = np.linalg.norm(moments @ operation.T - moments, axis=1).max()
            expected = bool(displacement < tolerance)
            actual = group.contain(operation, atol=tolerance)
            assert actual == expected, (rank, angle, displacement, actual, expected)


if __name__ == "__main__":
    coverage_file = os.environ.get("SPINSPG_COVERAGE_FILE")
    if coverage_file:
        import coverage

        tracker = coverage.Coverage(data_file=coverage_file, include=["*/spinspg/spin.py"])
        tracker.load()
        tracker.start()
    try:
        check(sys.argv[1], int(sys.argv[2]), int(sys.argv[3]))
    finally:
        if coverage_file:
            tracker.stop()
            tracker.save()
