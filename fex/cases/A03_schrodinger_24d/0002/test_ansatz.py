"""Unit tests for the analytical and numerical ansatz checks."""

import numpy as np

from analyze_ansatz import D, cq, mean_exp, residual_exp


def test_cq_at_origin() -> None:
    c, q = cq(np.zeros((1, D)))
    assert np.allclose(c, 1.0)
    assert np.allclose(q, 0.0)


def test_exact_exponential_residual() -> None:
    rng = np.random.default_rng(73)
    x = rng.uniform(-1, 1, size=(1000, D))
    assert np.max(np.abs(residual_exp(x, 1 / 3))) < 1e-15


def test_mean_scaling() -> None:
    assert np.isclose(mean_exp(1.0), 3 * mean_exp(1 / 3), rtol=1e-14)
