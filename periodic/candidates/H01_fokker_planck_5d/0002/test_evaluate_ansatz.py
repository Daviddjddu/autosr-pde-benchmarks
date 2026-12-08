"""Numerical regression tests for the ansatz diagnostics."""

import numpy as np

from evaluate_ansatz import (
    COEFFICIENTS,
    candidate_metrics,
    fields,
    finite_difference_residual,
    gibbs_normalization,
    sobol_points,
)


def test_potential_derivatives_against_finite_differences() -> None:
    x = sobol_points(power=5, seed=7)
    _, _, lap_v = fields(x)
    h = 1e-4
    v_center, _, _ = fields(x)
    lap_fd = np.zeros(len(x))
    for axis in range(len(COEFFICIENTS)):
        x_plus = x.copy()
        x_minus = x.copy()
        x_plus[:, axis] += h
        x_minus[:, axis] -= h
        v_plus, _, _ = fields(x_plus)
        v_minus, _, _ = fields(x_minus)
        lap_fd += (v_plus - 2.0 * v_center + v_minus) / h**2
    assert np.max(np.abs(lap_fd - lap_v)) < 2e-7


def test_gibbs_ansatz_has_zero_analytic_residual() -> None:
    x = sobol_points(power=8, seed=13)
    v, grad_sq, lap_v = fields(x)
    f = np.exp(-v)
    z_bar, _ = gibbs_normalization()
    metrics = candidate_metrics(
        "Gibbs",
        f,
        -f,
        f,
        grad_sq,
        lap_v,
        amplitude_override=1.0 / np.sqrt(z_bar),
    )
    assert metrics["lambda_L2_best"] == 0.0
    assert metrics["residual_rms"] == 0.0


def test_independent_difference_check_is_second_order() -> None:
    x = sobol_points(power=5, seed=17)
    z_bar, _ = gibbs_normalization()
    amplitude = 1.0 / np.sqrt(z_bar)
    coarse = finite_difference_residual(x, 0.02, amplitude)
    fine = finite_difference_residual(x, 0.01, amplitude)
    ratio = np.sqrt(np.mean(coarse**2)) / np.sqrt(np.mean(fine**2))
    assert 3.9 < ratio < 4.1
