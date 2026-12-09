"""Checks for the symbolic residual implementation and exact solution."""

import numpy as np

from analyze_ansatz import D, normalized_residual, sample_cube


def test_exact_ansatz_has_roundoff_residual() -> None:
    x = sample_cube(1000)
    residual = normalized_residual(x, 1 / 3, 1 / D)
    assert np.max(np.abs(residual)) < 1e-14


def test_both_amplitude_signs_solve_pde() -> None:
    x = sample_cube(1000)
    for amplitude in (-1 / 3, 1 / 3):
        residual = normalized_residual(x, amplitude, 1 / D)
        assert np.max(np.abs(residual)) < 1e-14


def test_wrong_amplitude_does_not_solve_pde() -> None:
    x = sample_cube(1000)
    residual = normalized_residual(x, 0.34, 1 / D)
    assert np.sqrt(np.mean(residual**2)) > 1e-3
