"""Small regression tests for the analytic transport calculation."""

import numpy as np

from analyze_solution import (
    D,
    K,
    central_pde_residual,
    symbolic_residual_correct_candidate,
    u,
)


def test_initial_condition_is_exact_for_final_phase_speed() -> None:
    x = np.linspace(-1, 1, D)
    assert u(0.0, x, 1.0) == np.sin(K * np.sum(x))


def test_exact_symbolic_transport_residual_vanishes() -> None:
    assert symbolic_residual_correct_candidate() == "0"


def test_finite_difference_residual_is_small_at_interior_point() -> None:
    x = np.full(D, 0.125)
    assert abs(central_pde_residual(0.6, x, 1.0, 1e-5)) < 1e-7
