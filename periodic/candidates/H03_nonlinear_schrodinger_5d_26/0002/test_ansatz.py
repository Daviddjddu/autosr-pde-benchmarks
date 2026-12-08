"""Tests for the analytic pieces used by analyze_ansatz.py."""

import numpy as np

from analyze_ansatz import C, D, normalized_amplitude, quotient, sample_points


def test_exponential_ansatz_has_constant_local_eigenvalue() -> None:
    points = sample_points(2**10)
    local_eigenvalue = quotient(points, np.ones(D), 1 / C)
    assert np.allclose(local_eigenvalue, -3.0, rtol=0, atol=2e-14)


def test_bessel_amplitude_is_exactly_normalized() -> None:
    amplitude = normalized_amplitude(1.0)
    # E[exp(2 sum cos(x_i)/d)] factors into I0(2/d)^d.
    from scipy.special import i0

    assert np.isclose(amplitude**2 * i0(2 / D) ** D, 1.0, rtol=0, atol=2e-15)
