"""Focused tests for formulas used by evaluate_ansatz.py."""

import numpy as np

from evaluate_ansatz import (
    C,
    bessel_mean_exp_minus_2v,
    boltzmann_residual_ratio,
    fields,
)


def test_derivatives_against_finite_differences() -> None:
    rng = np.random.default_rng(42)
    x = rng.uniform(0.0, 2.0 * np.pi, size=(5, C.size))
    v, grad_v, lap_v = fields(x)
    h = 2.0e-4
    grad_fd = np.empty_like(grad_v)
    lap_fd = np.zeros(x.shape[0])
    for axis in range(C.size):
        xp = x.copy()
        xm = x.copy()
        xp[:, axis] += h
        xm[:, axis] -= h
        vp, _, _ = fields(xp)
        vm, _, _ = fields(xm)
        grad_fd[:, axis] = (vp - vm) / (2.0 * h)
        lap_fd += (vp - 2.0 * v + vm) / h**2
    np.testing.assert_allclose(grad_v, grad_fd, rtol=1e-7, atol=1e-8)
    np.testing.assert_allclose(lap_v, lap_fd, rtol=2e-6, atol=2e-7)


def test_beta_one_has_zero_analytic_residual() -> None:
    rng = np.random.default_rng(7)
    x = rng.uniform(0.0, 2.0 * np.pi, size=(100, C.size))
    v, grad_v, lap_v = fields(x)
    assert boltzmann_residual_ratio(1.0, v, grad_v, lap_v) == 0.0


def test_bessel_series_converges() -> None:
    assert abs(bessel_mean_exp_minus_2v(20) - bessel_mean_exp_minus_2v(40)) < 1e-13
