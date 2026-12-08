"""Focused tests for the final committor construction."""

import numpy as np

from analyze_ansatz import GRID, exact_profile, generator_residual


def test_exact_profile_boundaries_monotonicity_and_symmetry() -> None:
    q, first, _, _ = exact_profile(GRID)
    assert q[0] == 0.0
    assert abs(q[-1] - 1.0) < 2e-15
    assert np.min(first) > 0.0
    assert np.max(np.abs(q + q[::-1] - 1.0)) < 2e-14


def test_exact_profile_satisfies_generator_equation() -> None:
    _, first, second, _ = exact_profile(GRID)
    residual = generator_residual(GRID, first, second)
    assert np.max(np.abs(residual)) < 2e-15
