"""Focused tests for the ansatz analysis."""

import mpmath as mp
import numpy as np

from analyze_ansatz import M_TEXT, D, high_precision_integral, residual_components


def test_exact_reduced_residual_in_float64() -> None:
    c_sum = np.linspace(-D, D, 101)
    q_sum = np.linspace(0, D, 101)
    _, reduced = residual_components(np.log(1 / 3), 1 / D, c_sum, q_sum)
    assert np.max(np.abs(reduced)) < 2e-15


def test_integral_matches_rounded_target() -> None:
    _, integral, _ = high_precision_integral(dps=100)
    assert abs(integral - mp.mpf(M_TEXT)) < mp.mpf("1e-52")
