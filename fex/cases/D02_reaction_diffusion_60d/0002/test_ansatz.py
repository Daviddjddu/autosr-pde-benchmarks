"""Regression tests for the candidate evaluation code."""

import numpy as np

from iteration_1_polynomial import D, features, forcing, operator_features


def test_exact_cubic_coefficient_vector_satisfies_pde() -> None:
    rng = np.random.default_rng(7)
    x = rng.random((100, D))
    coeff = np.array([0.0, 0.0, 0.0, 1.0])
    np.testing.assert_allclose(operator_features(x) @ coeff, forcing(x), atol=1e-14)


def test_exact_cubic_coefficient_vector_matches_boundary_data() -> None:
    rng = np.random.default_rng(8)
    x = rng.random((100, D))
    x[:, 13] = 1.0
    coeff = np.array([0.0, 0.0, 0.0, 1.0])
    np.testing.assert_allclose(features(x) @ coeff, (x**3).sum(axis=1), atol=1e-14)
