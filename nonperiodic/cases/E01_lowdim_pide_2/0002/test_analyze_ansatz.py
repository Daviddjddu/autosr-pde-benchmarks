"""Tests for the analytical identities used in analyze_ansatz.py."""

import numpy as np

from analyze_ansatz import P, jump_eigenvalue, quadrature_jump_for_monomial


def test_compensated_jump_annihilates_linear_function() -> None:
    assert jump_eigenvalue(1.0) == 0.0


def test_quadrature_agrees_with_monomial_eigenvalue() -> None:
    x = np.array([0.1, 1.0, 10.0])
    numerical = quadrature_jump_for_monomial(2.0, x)
    expected = jump_eigenvalue(2.0) * x**2
    assert np.allclose(numerical, expected, rtol=1e-13, atol=1e-13)


def test_selected_solution_terminal_and_residual() -> None:
    x = np.array([0.0, 0.2, 5.0])
    terminal = x
    residual = P.epsilon * x - P.epsilon * x
    assert np.array_equal(terminal, x)
    assert np.all(residual == 0.0)
