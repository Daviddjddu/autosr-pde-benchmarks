"""Regression tests for the ansatz diagnostics."""

import numpy as np

from evaluate_ansatz import fields, local_operator_ratio, normalization_series


def test_exact_boltzmann_state_has_zero_local_residual() -> None:
    rng = np.random.default_rng(20261026)
    x = rng.uniform(0.0, 2.0 * np.pi, size=(100, 5))
    v, grad_v_sq, lap_v = fields(x)
    residual = local_operator_ratio(v, grad_v_sq, lap_v, a=1.0, b=0.0)
    np.testing.assert_array_equal(residual, np.zeros_like(residual))


def test_normalization_series_is_converged() -> None:
    np.testing.assert_allclose(
        normalization_series(12), normalization_series(20), rtol=0.0, atol=1e-14
    )
