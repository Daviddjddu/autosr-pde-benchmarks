import numpy as np

from analysis_common import (
    DISKS,
    MU,
    exact_u,
    exposed_boundary_samples,
    forcing,
    in_domain,
)


def test_forcing_matches_eigenvalue_relation() -> None:
    x = np.array([0.13, -0.72])
    y = np.array([-0.31, 0.28])
    assert np.allclose(forcing(x, y), 2.0 * MU**2 * exact_u(x, y))


def test_disk_centers_are_excluded() -> None:
    x = np.array([disk[0] for disk in DISKS])
    y = np.array([disk[1] for disk in DISKS])
    assert not np.any(in_domain(x, y))


def test_boundary_sampler_includes_each_circle() -> None:
    x, y = exposed_boundary_samples(n_edge=12, n_circle=24)
    for cx, cy, radius in DISKS:
        radial_error = np.abs(np.hypot(x - cx, y - cy) - radius)
        assert np.count_nonzero(radial_error < 1e-12) >= 24
