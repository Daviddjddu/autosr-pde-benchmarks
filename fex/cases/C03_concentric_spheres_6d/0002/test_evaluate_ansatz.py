"""Focused checks for the final committor ansatz."""

import numpy as np

from evaluate_ansatz import (
    R_IN,
    R_OUT,
    q_exact,
    q_exact_derivatives,
    q_quadrature,
    radial_pde_residual,
)


def test_boundary_values_range_and_monotonicity() -> None:
    r = np.linspace(R_IN, R_OUT, 1001)
    q = q_exact(r)
    qp, _ = q_exact_derivatives(r)
    assert np.isclose(q[0], 1.0, atol=2e-15)
    assert np.isclose(q[-1], 0.0, atol=2e-15)
    assert np.all((q >= 0.0) & (q <= 1.0))
    assert np.all(qp < 0.0)


def test_analytic_pde_residual() -> None:
    r = np.linspace(R_IN, R_OUT, 1001)
    qp, qpp = q_exact_derivatives(r)
    residual = radial_pde_residual(r, qp, qpp)
    assert np.max(np.abs(residual)) < 2e-13


def test_closed_form_matches_adaptive_quadrature() -> None:
    r = np.linspace(R_IN, R_OUT, 31)
    expected = np.array([q_quadrature(float(x)) for x in r])
    assert np.allclose(q_exact(r), expected, atol=2e-15, rtol=2e-15)
