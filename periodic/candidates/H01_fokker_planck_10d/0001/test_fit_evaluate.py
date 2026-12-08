"""Focused checks for the symbolic and normalization calculations."""

import numpy as np

from fit_evaluate import (
    C,
    bessel_mean_exp_minus_2v,
    fields,
    operator_residual,
    polynomial,
)


def test_exact_exponential_has_zero_analytic_residual() -> None:
    rng = np.random.default_rng(314159)
    x = rng.uniform(0.0, 2.0 * np.pi, size=(100, C.size))
    v, grad_v_sq, lap_v = fields(x)
    f, fp, fpp = polynomial(3, v)
    residual = operator_residual(f, fp, fpp, grad_v_sq, lap_v)
    np.testing.assert_array_equal(residual, np.zeros_like(residual))


def test_field_derivatives_against_finite_differences() -> None:
    rng = np.random.default_rng(271828)
    x = rng.uniform(0.0, 2.0 * np.pi, size=(20, C.size))
    v, grad_v_sq, lap_v = fields(x)
    h = 2.0e-4
    numerical_grad_sq = np.zeros(x.shape[0])
    numerical_lap = np.zeros(x.shape[0])
    for axis in range(C.size):
        xp = x.copy()
        xm = x.copy()
        xp[:, axis] += h
        xm[:, axis] -= h
        vp = fields(xp)[0]
        vm = fields(xm)[0]
        numerical_grad_sq += ((vp - vm) / (2.0 * h)) ** 2
        numerical_lap += (vp - 2.0 * v + vm) / h**2
    np.testing.assert_allclose(grad_v_sq, numerical_grad_sq, rtol=2e-7, atol=2e-9)
    np.testing.assert_allclose(lap_v, numerical_lap, rtol=2e-6, atol=2e-7)


def test_bessel_normalization_value_and_convergence() -> None:
    mean, final_harmonic, last_term = bessel_mean_exp_minus_2v()
    assert final_harmonic >= 12
    assert last_term < 1e-15
    np.testing.assert_allclose(mean, 1.662918683340008, rtol=0.0, atol=5e-15)
