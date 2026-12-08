"""Small regression tests for the analytic cancellation and normalization."""

import numpy as np

from analyze_ansatz import C, D, exponential_quotient, normalized_amplitude, potential


def test_potential_is_periodic() -> None:
    x = np.array([[0.1, 1.2, 2.3, 3.4, 4.5]])
    shifted = x.copy()
    shifted[0, 3] += 2.0 * np.pi
    assert np.allclose(potential(x), potential(shifted))


def test_normalized_amplitude_matches_given_constant() -> None:
    assert abs(normalized_amplitude(1.0 / D) - 1.0 / C) < 2e-13


def test_analytic_ansatz_has_machine_precision_quotient_residual() -> None:
    x = np.array(
        [
            [0.0, 0.1, 1.0, 2.0, 3.0],
            [0.5, 1.5, 2.5, 3.5, 4.5],
            [2.0 * np.pi - 1e-8, 0.0, np.pi, 0.7, 5.1],
        ]
    )
    quotient = exponential_quotient(x, 1.0 / D, 1.0 / C)
    assert np.max(np.abs(quotient + 3.0)) < 5e-12
