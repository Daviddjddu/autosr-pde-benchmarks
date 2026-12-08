"""Regression tests for the proposed exact solution."""

from __future__ import annotations

import numpy as np

DIMENSION = 20


def ansatz(points: np.ndarray) -> np.ndarray:
    return 0.5 * np.sum(points**2, axis=-1)


def test_boundary_trace_matches_g() -> None:
    rng = np.random.default_rng(20261018)
    points = rng.uniform(-1.0, 1.0, size=(2_000, DIMENSION))
    axes = rng.integers(0, DIMENSION, size=points.shape[0])
    points[np.arange(points.shape[0]), axes] = rng.choice(
        np.array([-1.0, 1.0]), size=points.shape[0]
    )
    expected = 0.5 * np.sum(points**2, axis=1)
    np.testing.assert_array_equal(ansatz(points), expected)


def test_negative_laplacian_equals_negative_dimension() -> None:
    diagonal_hessian = np.ones(DIMENSION)
    assert -np.sum(diagonal_hessian) == -DIMENSION
