"""Constraint and symmetry tests for the boundary-exact ansatz family."""

import numpy as np

from fit_ansatz import make_candidate


def test_selected_family_has_exact_boundary_values() -> None:
    candidate = make_candidate("iteration_4")
    theta = np.array([-1.8, -1.3, 1.8, 1.33, 0.3])
    s = np.linspace(np.sqrt(1 - np.sqrt(0.2)), np.sqrt(1 + np.sqrt(0.2)), 101)
    r = np.sqrt(np.maximum((0.2 - (s**2 - 1) ** 2) / 0.3, 0.0))
    np.testing.assert_allclose(candidate.qfun(s, r, *theta), 1.0, atol=3e-15)
    np.testing.assert_allclose(candidate.qfun(-s, r, *theta), 0.0, atol=3e-15)


def test_selected_family_is_symmetric_and_bounded() -> None:
    candidate = make_candidate("iteration_4")
    theta = np.array([-1.8, -1.3, 1.8, 1.33, 0.3])
    rng = np.random.default_rng(20261018)
    s = rng.uniform(0.0, 4.0, 500)
    r = rng.uniform(0.0, 6.0, 500)
    exterior = (s**2 - 1) ** 2 + 0.3 * r**2 > 0.2
    s = s[exterior]
    r = r[exterior]
    qplus = candidate.qfun(s, r, *theta)
    qminus = candidate.qfun(-s, r, *theta)
    np.testing.assert_allclose(qminus, 1.0 - qplus, atol=2e-15)
    assert np.all((qplus >= 0.0) & (qplus <= 1.0))
    assert np.all((qminus >= 0.0) & (qminus <= 1.0))


def test_tail_is_finite_and_approaches_correct_well() -> None:
    candidate = make_candidate("iteration_4")
    theta = np.array([-1.8, -1.3, 1.8, 1.33, 0.3])
    s = np.array([10.0, 100.0])
    r = np.full_like(s, 0.1)
    q = candidate.qfun(s, r, *theta)
    residual = candidate.residual_fun(s, r, *theta)
    assert q[1] > q[0] > 0.99
    assert np.all(np.isfinite(residual))
