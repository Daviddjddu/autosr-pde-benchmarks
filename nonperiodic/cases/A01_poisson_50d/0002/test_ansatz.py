"""Focused tests for the analytical ansatz verification code."""

from __future__ import annotations

import numpy as np

from analyze_ansatz import DIMENSION, boundary_data, laplacian_proposed_u, proposed_u


def test_proposed_function_matches_boundary_data_everywhere() -> None:
    rng = np.random.default_rng(9)
    x = rng.uniform(-1.0, 1.0, size=(31, DIMENSION))
    assert np.array_equal(proposed_u(x), boundary_data(x))


def test_laplacian_is_dimension() -> None:
    x = np.zeros((7, DIMENSION))
    assert np.array_equal(laplacian_proposed_u(x), np.full(7, DIMENSION))
