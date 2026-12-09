"""Unit tests for the core ansatz diagnostics."""

import numpy as np

from analyze_ansatz import (
    MU,
    analytic_pde_residual,
    exact_u,
    geometry_diagnostics,
    make_geometry,
)


def test_geometry_is_valid() -> None:
    centers, radii = make_geometry()
    diagnostics = geometry_diagnostics(centers, radii)
    assert centers.shape == (125, 3)
    assert radii.shape == (125,)
    assert diagnostics["minimum_cube_clearance"] > 0
    assert diagnostics["minimum_sphere_gap"] > 0


def test_closed_form_satisfies_pde_analytically() -> None:
    rng = np.random.default_rng(1234)
    points = rng.uniform(-1, 1, size=(100, 3))
    np.testing.assert_array_equal(analytic_pde_residual(points), 0.0)


def test_closed_form_gradient_identity() -> None:
    rng = np.random.default_rng(5678)
    points = rng.uniform(-1, 1, size=(20, 3))
    h = 1e-6
    axis = 1
    shift = np.zeros_like(points)
    shift[:, axis] = h
    numerical = (exact_u(points + shift) - exact_u(points - shift)) / (2 * h)
    analytical = MU * np.cos(MU * points[:, axis]) * exact_u(points)
    np.testing.assert_allclose(numerical, analytical, rtol=2e-8, atol=2e-8)
