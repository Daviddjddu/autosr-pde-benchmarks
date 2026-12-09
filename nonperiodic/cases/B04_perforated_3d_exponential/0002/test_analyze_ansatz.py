"""Unit tests for the reproducible ansatz diagnostics."""

import numpy as np

from analyze_ansatz import (
    geometry,
    model_minus_laplacian,
    prescribed_f,
    sample_boundary,
)


def test_geometry_order_and_radii() -> None:
    centers, radii = geometry()
    assert centers.shape == (125, 3)
    np.testing.assert_array_equal(centers[0], [-0.8, -0.8, -0.8])
    np.testing.assert_array_equal(centers[1], [-0.8, -0.8, -0.4])
    np.testing.assert_array_equal(centers[-1], [0.8, 0.8, 0.8])
    assert np.all((0.06 <= radii) & (radii < 0.12))


def test_boundary_sampler_hits_cube_and_each_sphere() -> None:
    centers, radii = geometry()
    points = sample_boundary(
        np.random.default_rng(123), centers, radii, n_cube=30, n_per_sphere=2
    )
    assert np.all(np.max(np.abs(points[:30]), axis=1) == 1.0)
    sphere_points = points[30:].reshape(125, 2, 3)
    distances = np.linalg.norm(sphere_points - centers[:, None, :], axis=2)
    expected = np.repeat(radii[:, None], 2, axis=1)
    np.testing.assert_allclose(distances, expected, rtol=0.0, atol=2e-16)


def test_exact_ansatz_satisfies_pde() -> None:
    points = np.random.default_rng(456).uniform(-1.0, 1.0, size=(100, 3))
    computed = model_minus_laplacian(points, 0.0, np.ones(3))
    np.testing.assert_allclose(computed, prescribed_f(points), rtol=0.0, atol=0.0)
