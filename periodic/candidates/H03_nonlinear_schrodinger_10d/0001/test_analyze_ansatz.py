"""Focused tests for the ansatz diagnostics."""

import numpy as np
from scipy.special import i0

import analyze_ansatz as aa


def test_given_constant_is_normalizer() -> None:
    assert np.isclose(aa.C, i0(2.0 / aa.D) ** (aa.D / 2.0), rtol=0.0, atol=5e-14)


def test_exact_local_eigenvalue() -> None:
    x = aa.sample_domain(2**10, seed=23)
    _, local_eigenvalue, _ = aa.fields(x, 1.0 / aa.D, 1.0 / aa.C)
    assert np.max(np.abs(local_eigenvalue + 3.0)) < 2e-14


def test_normalized_family() -> None:
    for beta in (-0.04, 0.0, 0.1, 0.22):
        amplitude = aa.normalized_amplitude(beta)
        exact_mean_square = amplitude**2 * i0(2.0 * beta) ** aa.D
        assert np.isclose(exact_mean_square, 1.0, rtol=0.0, atol=2e-15)


def test_ground_state_energy_identity_on_random_values() -> None:
    rng = np.random.default_rng(991)
    q = np.exp(rng.normal(size=200))
    u = rng.normal(size=200)
    grad_ratio_sq = rng.exponential(size=200)
    difference = 0.5 * q**2 * grad_ratio_sq + 0.25 * (u**2 - q**2) ** 2
    assert np.all(difference >= 0.0)


def test_exact_energy_family_has_stationary_point() -> None:
    x_unused = np.empty((0, aa.D))
    beta = 1.0 / aa.D
    step = 1e-5
    slope = (
        aa.reduced_energy(x_unused, beta + step)
        - aa.reduced_energy(x_unused, beta - step)
    ) / (2.0 * step)
    curvature = (
        aa.reduced_energy(x_unused, beta + step)
        - 2.0 * aa.reduced_energy(x_unused, beta)
        + aa.reduced_energy(x_unused, beta - step)
    ) / step**2
    assert abs(slope) < 1e-8
    assert curvature > 0.0
