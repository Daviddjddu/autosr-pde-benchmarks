"""Small analytic regression tests for the ansatz diagnostic helpers."""

import numpy as np

from analyze_ansatz import DIMENSION, correction_laplacian_negated, rhs_for_quadratic


def test_quadratic_rhs_matches_problem() -> None:
    assert rhs_for_quadratic(0.5) == -DIMENSION


def test_correction_formula_at_origin() -> None:
    origin = np.zeros((1, DIMENSION))
    # -Delta product_i(1-x_i^2) = 2d at x=0.
    assert correction_laplacian_negated(origin)[0] == 2 * DIMENSION
