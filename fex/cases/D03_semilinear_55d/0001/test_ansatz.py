"""Regression tests for the final exact ansatz."""

import numpy as np

from iteration3_verify import D, analytic_residual, ansatz, c_feature


def test_pde_identity_at_representative_points() -> None:
    rng = np.random.default_rng(4242)
    points = rng.uniform(-1.0, 1.0, size=(1000, D))
    assert np.max(np.abs(analytic_residual(points))) < 5e-14


def test_boundary_and_positive_range() -> None:
    rng = np.random.default_rng(4343)
    points = rng.uniform(-1.0, 1.0, size=(1000, D))
    points[:, 7] = 1.0
    values = ansatz(points)
    assert np.array_equal(values, np.exp(c_feature(points)))
    assert np.all(values >= np.exp(np.cos(1.0)))
    assert np.all(values <= np.e)
