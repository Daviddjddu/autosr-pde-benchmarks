"""Unit checks for the ansatz evaluation helpers."""

import numpy as np

from evaluate_ansatz import D, fit_iteration_1, fit_iteration_2, sample_boundary, target


def test_boundary_sampler_lies_on_boundary() -> None:
    rng = np.random.default_rng(7)
    x = sample_boundary(rng, 100)
    assert x.shape == (100, D)
    assert np.all(np.any(np.abs(x) == 1.0, axis=1))


def test_all_quadratic_fit_formulations_recover_exact_coefficients() -> None:
    rng = np.random.default_rng(11)
    x = sample_boundary(rng, 500)
    for formulation in ("raw_joint", "dimensionless_balanced", "staged"):
        a, c = fit_iteration_1(x, formulation)
        assert np.isclose(a, 0.5, atol=1e-11)
        assert np.isclose(c, 0.0, atol=1e-11)


def test_harmonic_affine_correction_vanishes() -> None:
    rng = np.random.default_rng(13)
    x = sample_boundary(rng, 500)
    coefficients = fit_iteration_2(x)
    assert np.max(np.abs(coefficients)) < 1e-12
    assert np.array_equal(target(x), 0.5 * np.sum(x * x, axis=1))
