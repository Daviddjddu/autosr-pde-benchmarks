"""Numerical consistency tests for the ansatz analysis."""

import numpy as np
from scipy.special import mathieu_a

from analyze_ansatz import (
    AMPLITUDES,
    coefficients_log_fit,
    exponential_state,
    metrics,
    spectral_reference,
)


def test_spectral_reference_matches_mathieu_characteristic_value() -> None:
    for amplitude in AMPLITUDES:
        reference = spectral_reference(float(amplitude), points=2048)
        exact = mathieu_a(0, 2.0 * amplitude) / 4.0
        assert abs(reference.eigenvalue - exact) < 2e-12
        assert abs(np.mean(reference.u**2) - 1.0) < 2e-14
        assert np.min(reference.u) > 0.0


def test_three_harmonics_improve_over_perturbative_state() -> None:
    reference = spectral_reference(float(np.max(AMPLITUDES)), points=4096)
    perturbative = metrics(reference, np.array([-reference.amplitude]))
    refined = metrics(reference, coefficients_log_fit(reference, 3))
    assert refined["energy_abs_error"] < perturbative["energy_abs_error"] / 10_000
    assert refined["wave_max_rel"] < perturbative["wave_max_rel"] / 500
    assert refined["residual_l2"] < perturbative["residual_l2"] / 100


def test_exponential_state_is_normalized_and_positive() -> None:
    x = 2.0 * np.pi * np.arange(4096) / 4096
    state = exponential_state(x, np.array([-0.18, -0.004, -0.00016]))
    assert abs(np.mean(state**2) - 1.0) < 2e-15
    assert np.min(state) > 0.0
