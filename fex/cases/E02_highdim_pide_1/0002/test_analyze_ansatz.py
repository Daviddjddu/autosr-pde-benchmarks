import numpy as np

from analyze_ansatz import P, design_matrix, residual


def test_exact_candidate_has_zero_residual() -> None:
    tau = np.array([0.0, 0.2, 1.0])
    q = np.array([0.0, 1.0, 9.0])
    assert np.allclose(residual(tau, q, np.zeros(3)), 0.0)


def test_radial_correction_residual_matches_operator() -> None:
    tau = np.array([0.5])
    q = np.array([2.0])
    coeffs = np.array([0.0, 0.0, 1.0])
    assert np.allclose(residual(tau, q, coeffs), 0.5 * P.forcing - 2.0)


def test_design_columns_match_individual_residuals() -> None:
    tau = np.array([0.25, 0.75])
    q = np.array([1.0, 4.0])
    matrix = design_matrix(tau, q, 3)
    for index in range(3):
        coeffs = np.zeros(3)
        coeffs[index] = 1.0
        assert np.allclose(matrix[:, index], residual(tau, q, coeffs))
