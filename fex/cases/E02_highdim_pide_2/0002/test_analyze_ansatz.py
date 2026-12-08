"""Unit tests for the identities used in the PIDE ansatz check."""

import numpy as np

from analyze_ansatz import d, forcing, residual, spatial_operator_of_q


def test_spatial_operator_matches_forcing() -> None:
    x = np.array([[0.0] * d, [1.0] * d, np.linspace(-2.0, 2.0, d)])
    spatial, _ = spatial_operator_of_q(x)
    np.testing.assert_allclose(spatial, forcing(x), rtol=0.0, atol=2e-15)


def test_stationary_candidate_residual_is_zero() -> None:
    x = np.full((4, d), 0.25)
    t = np.array([0.0, 0.2, 0.8, 1.0])
    np.testing.assert_allclose(residual(x, t, "stationary", 0.0), 0.0, atol=2e-15)
