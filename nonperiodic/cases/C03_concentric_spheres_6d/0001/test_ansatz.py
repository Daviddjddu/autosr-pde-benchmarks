"""Regression tests for the final explicit ansatz."""

import numpy as np

from iteration3_closed_form import A, R, q_closed, symbolic_residual


def test_boundary_values_and_range() -> None:
    r = np.linspace(A, R, 1001)
    q = np.asarray(q_closed(r))
    assert np.isclose(q[0], 1.0, atol=2e-15)
    assert np.isclose(q[-1], 0.0, atol=2e-15)
    assert np.all((q >= 0.0) & (q <= 1.0))


def test_strictly_decreasing() -> None:
    r = np.linspace(A, R, 1001)
    assert np.all(np.diff(np.asarray(q_closed(r))) < 0.0)


def test_symbolic_pde_residual() -> None:
    assert symbolic_residual() == 0
