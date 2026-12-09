"""Small invariant tests for analyze_ansatz.py."""

import numpy as np

from analyze_ansatz import D, c_field, candidate, forcing, q_field


def test_analytic_pde_identity() -> None:
    rng = np.random.default_rng(11)
    x = rng.uniform(-1.0, 1.0, size=(20, D))
    c = c_field(x)
    u = candidate(x)
    laplacian = (q_field(x) - c) * u
    residual = -laplacian + u + u**2 - forcing(x)
    np.testing.assert_allclose(residual, 0.0, atol=2e-15, rtol=0.0)


def test_positive_and_boundary_formula() -> None:
    rng = np.random.default_rng(12)
    x = rng.uniform(-1.0, 1.0, size=(30, D))
    x[:, 7] = 1.0
    u = candidate(x)
    assert np.all(u > 0.0)
    np.testing.assert_array_equal(u, np.exp(c_field(x)))
