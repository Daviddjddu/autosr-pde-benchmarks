"""Checks for the double-well ansatz analysis."""

import numpy as np
from scipy.special import mathieu_a

from fit_ansatz import exponential_state, reference_solution


def test_reference_matches_mathieu_characteristic_value() -> None:
    x = 2.0 * np.pi * np.arange(2048) / 2048
    energy, _, _ = reference_solution(x)
    assert abs(energy - mathieu_a(0, 2.5)) < 1e-13


def test_exponential_ansatz_constraints() -> None:
    x = 2.0 * np.pi * np.arange(4096) / 4096
    psi, _, _ = exponential_state(x, np.array([-1.0, 0.1, -0.01]))
    assert abs(np.mean(psi**2) - 1.0) < 2e-15
    assert np.min(psi) > 0.0
    assert np.max(np.abs(psi[:2048] - psi[2048:])) < 2e-15
