"""Regression tests for the ansatz diagnostics."""

import numpy as np

from evaluate_ansatz import (
    C_COEFF,
    finite_difference_operator,
    normalization_series,
    potential_and_derivatives,
)


def test_potential_derivatives_against_centered_differences() -> None:
    rng = np.random.default_rng(17)
    x = rng.uniform(0.0, 2 * np.pi, size=(20, 5))
    v, grad_v, lap_v = potential_and_derivatives(x)
    h = 1e-4
    grad_fd = np.zeros_like(x)
    lap_fd = np.zeros(x.shape[0])
    for axis in range(5):
        xp = x.copy()
        xm = x.copy()
        xp[:, axis] += h
        xm[:, axis] -= h
        vp = potential_and_derivatives(xp)[0]
        vm = potential_and_derivatives(xm)[0]
        grad_fd[:, axis] = (vp - vm) / (2 * h)
        lap_fd += (vp - 2 * v + vm) / h**2
    np.testing.assert_allclose(grad_v, grad_fd, rtol=2e-8, atol=2e-9)
    np.testing.assert_allclose(lap_v, lap_fd, rtol=2e-6, atol=1e-7)


def test_normalization_series_is_converged_and_positive() -> None:
    z_12 = normalization_series(12)
    z_30 = normalization_series(30)
    assert z_30 > 0.0
    assert abs(z_12 - z_30) < 1e-14
    np.testing.assert_allclose(z_30, 2.2029630421110724, rtol=1e-14)


def test_stationary_density_residual_has_second_order_convergence() -> None:
    rng = np.random.default_rng(23)
    x = rng.uniform(0.0, 2 * np.pi, size=(128, C_COEFF.size))
    scale = normalization_series(30) ** -0.5
    coarse, _ = finite_difference_operator(x, 1 / 16, scale)
    fine, _ = finite_difference_operator(x, 1 / 32, scale)
    ratio = np.sqrt(np.mean(coarse**2)) / np.sqrt(np.mean(fine**2))
    assert 3.9 < ratio < 4.1
