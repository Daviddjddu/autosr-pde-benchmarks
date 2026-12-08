"""Tests for the ansatz diagnostic implementation."""

import numpy as np

from analyze_ansatz import (
    DIM,
    fit_coefficient,
    nodes_weights,
    polynomial_profile,
    sine_profile,
    tensor_metrics,
)


def test_exact_sine_metrics() -> None:
    x, w = nodes_weights(128)
    metrics = tensor_metrics("exact sine", float("nan"), sine_profile(x), x, w)
    assert np.isclose(metrics.amplitude_10d, 32.0, rtol=0.0, atol=1e-10)
    assert np.isclose(metrics.rayleigh_lambda, DIM * np.pi**2, rtol=0.0, atol=1e-10)
    assert metrics.relative_strong_residual < 2e-8
    assert metrics.l2_error_to_exact < 1e-7
    assert metrics.boundary_max < 2e-15


def test_corrected_polynomial_improves_quadratic() -> None:
    x, w = nodes_weights(128)
    quadratic = tensor_metrics(
        "quadratic product", 0.0, polynomial_profile(x, 0.0), x, w
    )
    coefficient, _ = fit_coefficient("rayleigh", order=128)
    corrected = tensor_metrics(
        "corrected polynomial",
        coefficient,
        polynomial_profile(x, coefficient),
        x,
        w,
    )
    assert corrected.lambda_error < quadratic.lambda_error
    assert corrected.relative_strong_residual < quadratic.relative_strong_residual
    assert corrected.l2_error_to_exact < quadratic.l2_error_to_exact


def test_fits_are_quadrature_stable() -> None:
    for objective in ("rayleigh", "strong_residual", "l2_to_exact"):
        coefficient_64, _ = fit_coefficient(objective, order=64)
        coefficient_128, _ = fit_coefficient(objective, order=128)
        assert abs(coefficient_64 - coefficient_128) < 1e-5
