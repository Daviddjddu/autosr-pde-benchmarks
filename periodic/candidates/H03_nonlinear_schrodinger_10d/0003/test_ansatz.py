"""Focused tests for the proposed exact ansatz."""

import numpy as np
from scipy.special import i0

from analyze_ansatz import C_GIVEN, D, quotient_residual, sample_angles, summaries


def test_constant_encodes_normalization() -> None:
    expected_c = i0(2 / D) ** (D / 2)
    # The decimal supplied in the problem is a rounded representation.
    assert abs(C_GIVEN - expected_c) < 2e-14


def test_exact_pointwise_pde_identity() -> None:
    points = sample_angles(2**10, seed=731)
    cosine_sum, sine_square_sum = summaries(points)
    residual = quotient_residual(
        cosine_sum,
        sine_square_sum,
        a=1 / D,
        amplitude=1 / C_GIVEN,
        eigenvalue=-3,
    )
    assert np.max(np.abs(residual)) < 5e-14


def test_required_mean_square_normalization() -> None:
    mean_square = i0(2 / D) ** D / C_GIVEN**2
    assert abs(mean_square - 1) < 4e-14
