"""Regression tests for the ansatz analysis."""

import numpy as np
from scipy.special import mathieu_b

import analyze_ansatz as aa


def test_reference_matches_mathieu_characteristic_value() -> None:
    value, _ = aa.sine_odd_reference(30)
    assert abs(value - mathieu_b(1, aa.Q)) < 1e-12


def test_reference_is_normalized_and_has_required_symmetry() -> None:
    _, coefficients = aa.sine_odd_reference(30)
    values = aa.evaluate_sine_series(coefficients)
    assert abs(np.mean(values**2) - 1.0) < 2e-14
    half_period_shift = np.roll(values, aa.N_GRID // 2)
    reflected = np.roll(values[::-1], 1)
    assert np.max(np.abs(half_period_shift + values)) < 2e-14
    assert np.max(np.abs(reflected + values)) < 2e-14


def test_three_term_ritz_is_variational_upper_bound() -> None:
    reference, _ = aa.sine_odd_reference(50)
    approximate, _ = aa.sine_odd_reference(3)
    assert approximate >= reference
    assert approximate - reference < 6e-5
