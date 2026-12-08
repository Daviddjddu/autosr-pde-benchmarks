"""Focused tests for the Fourier-Galerkin construction."""

import numpy as np

from analyze_ansatz import evaluate_series, ground_state, hamiltonian


def test_hamiltonian_is_symmetric() -> None:
    matrix = hamiltonian(12)
    assert np.array_equal(matrix, matrix.T)


def test_ground_state_is_normalized_and_variational() -> None:
    value, coeff = ground_state(12)
    assert abs(coeff @ coeff - 1.0) < 1e-14
    assert abs(coeff @ hamiltonian(12) @ coeff - value) < 1e-12


def test_required_continuous_normalization() -> None:
    _, coeff = ground_state(12)
    x = 2.0 * np.pi * np.arange(32768) / 32768
    psi = evaluate_series(coeff, x)
    assert abs(np.mean(psi**2) - 1.0) < 2e-14


def test_spectral_convergence() -> None:
    value_20, _ = ground_state(20)
    value_40, _ = ground_state(40)
    assert abs(value_20 - value_40) < 1e-13
