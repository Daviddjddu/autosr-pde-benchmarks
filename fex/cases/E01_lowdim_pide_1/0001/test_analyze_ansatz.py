"""Small regression tests for the analytic jump calculation."""

import numpy as np

from analyze_ansatz import jump_eigenvalue, jump_operator_linear_quadrature


def test_compensation_annihilates_linear_profile() -> None:
    x = np.array([0.0, 1e-9, 1.0, 1e4])
    assert np.max(np.abs(jump_operator_linear_quadrature(x))) < 1e-11


def test_constant_and_linear_modes_have_zero_eigenvalue() -> None:
    assert abs(jump_eigenvalue(0.0)) < 1e-15
    assert abs(jump_eigenvalue(1.0)) < 1e-15
