"""Regression tests for the three ansatz-analysis iterations."""

import numpy as np
import sympy as sp

from iteration2_collocation import D, K, design
from iteration3_verify import EXACT_E_Z2, LAMBDA, THETA, F, M, S


def test_exact_operator_balance() -> None:
    assert EXACT_E_Z2 == M**2 + S**2
    assert THETA**2 + LAMBDA * EXACT_E_Z2 - F == 0.0


def test_compensated_quadratic_increment_identity() -> None:
    rng = np.random.default_rng(9)
    x = rng.normal(size=D)
    z = rng.normal(M, S, size=D)
    increment = np.mean((x + z) ** 2) - np.mean(x**2) - np.dot(2.0 * x / D, z)
    assert np.isclose(increment, np.mean(z**2), rtol=2e-14, atol=2e-14)


def test_richer_correction_family_has_no_null_direction() -> None:
    rng = np.random.default_rng(10)
    t = rng.uniform(size=50)
    x = rng.normal(size=(50, D))
    a, _, _ = design(t, x)
    assert np.linalg.matrix_rank(a) == 3


def test_symbolic_first_iteration() -> None:
    c = sp.symbols("c", real=True)
    assert sp.solve(sp.Eq(-c, 0), c) == [0]
    assert K == F
