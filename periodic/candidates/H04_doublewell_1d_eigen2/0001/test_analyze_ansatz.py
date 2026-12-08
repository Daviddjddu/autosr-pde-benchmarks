"""Numerical consistency tests for the saved Mathieu ansatz analysis."""

import numpy as np
from scipy.special import mathieu_b

from analyze_ansatz import Q, evaluate_series, galerkin_fit, odd_matrix


def test_spectral_reference_matches_mathieu_characteristic_value() -> None:
    reference = galerkin_fit(30)
    assert abs(reference.eigenvalue - mathieu_b(1, Q)) < 1e-13


def test_selected_ansatz_has_required_normalization_and_boundary_condition() -> None:
    selected = galerkin_fit(5)
    assert (
        abs(np.pi * selected.coefficients @ selected.coefficients - 2.0 * np.pi) < 1e-13
    )
    x = np.linspace(0.0, 2.0 * np.pi, 101)
    assert (
        np.max(
            np.abs(
                evaluate_series(selected, x) - evaluate_series(selected, x + 2 * np.pi)
            )
        )
        < 2e-14
    )


def test_odd_sector_matrix_is_symmetric() -> None:
    matrix, modes = odd_matrix(8)
    assert np.array_equal(matrix, matrix.T)
    assert np.array_equal(modes, np.arange(1, 17, 2))
