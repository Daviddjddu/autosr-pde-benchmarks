"""Exact-identity checks for the selected ansatz."""

import numpy as np

from evaluate_ansatz import exact_solution, forcing, power_sum_design


def test_exact_ansatz_has_zero_pde_residual() -> None:
    rng = np.random.default_rng(41)
    points = rng.random((100, 60))
    coefficients = np.array([1.0, 0.0, 0.0, 0.0])
    np.testing.assert_array_equal(
        power_sum_design(points, operator=True) @ coefficients,
        forcing(points),
    )


def test_exact_ansatz_matches_all_sampled_faces() -> None:
    rng = np.random.default_rng(43)
    coefficients = np.array([1.0, 0.0, 0.0, 0.0])
    for coordinate in range(60):
        for side in (0.0, 1.0):
            points = rng.random((10, 60))
            points[:, coordinate] = side
            np.testing.assert_array_equal(
                power_sum_design(points, operator=False) @ coefficients,
                exact_solution(points),
            )
