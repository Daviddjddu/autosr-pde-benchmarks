"""Regression tests for the separable double-well Rayleigh--Ritz calculation."""

import numpy as np
from scipy.special import mathieu_a

from analyze_doublewell import A_STRONG, A_WEAK, product_lambda, ritz_factor


def test_ritz_characteristic_values_match_mathieu() -> None:
    strong, _, _ = ritz_factor(A_STRONG, 10)
    weak, _, _ = ritz_factor(A_WEAK, 10)
    assert np.isclose(strong, mathieu_a(0, A_STRONG / 2), atol=1e-13)
    assert np.isclose(weak, mathieu_a(0, A_WEAK / 2), atol=1e-13)


def test_product_converges_and_is_normalized() -> None:
    lam1, _, _, _, _ = product_lambda(1)
    lam5, residual5, _, strong5, weak5 = product_lambda(5)
    assert lam5 < lam1  # Rayleigh--Ritz upper bounds improve with the basis.
    assert residual5 < 2e-8
    assert np.isclose(np.dot(strong5, strong5), 1.0, atol=1e-14)
    assert np.isclose(np.dot(weak5, weak5), 1.0, atol=1e-14)
