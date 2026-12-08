"""Focused regression tests for the transport-ansatz calculations."""

import numpy as np

from analyze_ansatz import TRANSPORT_SPEED, D, analytic_residual, solution


def test_constrained_wave_has_zero_analytic_residual() -> None:
    t = np.array([0.0, 0.2, 1.0])
    x = np.zeros((3, D))
    assert np.allclose(analytic_residual(t, x, omega=1.0), 0.0, atol=1e-13)


def test_final_wave_is_invariant_along_characteristic() -> None:
    x0 = np.linspace(-1.0, 1.0, D)[None, :]
    t = np.array([0.0, 0.25, 0.75, 1.0])
    x = x0 - TRANSPORT_SPEED * t[:, None]
    values = solution(t, x, omega=1.0)
    assert np.allclose(values, values[0], atol=1e-13)
