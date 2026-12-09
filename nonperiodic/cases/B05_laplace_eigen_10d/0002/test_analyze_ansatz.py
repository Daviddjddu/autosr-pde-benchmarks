"""Checks for the tensor-product diagnostics and final exact ansatz."""

import numpy as np

import analyze_ansatz as analysis


def test_exact_sine_metrics() -> None:
    metrics = analysis.evaluate("exact_sine", analysis.sine_factor(analysis.xq), None)
    assert np.isclose(metrics.one_dimensional_norm_sq, 0.5, atol=1e-13)
    assert np.isclose(metrics.tensor_normalization, 32.0, atol=1e-11)
    assert np.isclose(metrics.rayleigh_lambda, 10.0 * np.pi**2, atol=1e-10)
    assert metrics.relative_residual < 1e-12
    assert metrics.endpoint_max_abs < 1e-14


def test_exact_sine_is_positive_interior() -> None:
    interior = np.linspace(0.0, 1.0, 1002)[1:-1]
    assert np.all(analysis.sine_factor(interior)[0] > 0.0)


def test_variational_ordering() -> None:
    quadratic_rayleigh, _ = analysis.objectives(0.0)
    fitted = analysis.minimize_scalar(
        lambda a: analysis.objectives(float(a))[0],
        bounds=(-3.9, 50.0),
        method="bounded",
    )
    assert fitted.success
    assert 10.0 * np.pi**2 <= fitted.fun < quadratic_rayleigh
