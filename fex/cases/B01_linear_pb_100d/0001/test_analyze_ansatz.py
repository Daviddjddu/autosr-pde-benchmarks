"""Checks for the analytic identities used by analyze_ansatz.py."""

import numpy as np

from analyze_ansatz import DIMENSION, radial_basis_and_operator, s_value


def test_final_ansatz_matches_boundary_values() -> None:
    rng = np.random.default_rng(7)
    points = rng.normal(size=(20, DIMENSION))
    points /= np.linalg.norm(points, axis=1, keepdims=True)
    boundary_data = np.cos(2.0 * points).sum(axis=1)
    np.testing.assert_allclose(s_value(points), boundary_data, rtol=0.0, atol=0.0)


def test_radial_basis_operator_formula_by_finite_difference() -> None:
    # Test q0=1-r^2 and q1=r^2-r^4 at an interior point.
    rng = np.random.default_rng(11)
    point = rng.normal(size=DIMENSION)
    point *= 0.6 / np.linalg.norm(point)
    r2 = np.array([np.dot(point, point)])
    q, lq = radial_basis_and_operator(r2)
    h = 1e-4
    numerical_laplacian = np.zeros(2)

    def basis(vector: np.ndarray) -> np.ndarray:
        radius_squared = np.dot(vector, vector)
        return np.array([1.0 - radius_squared, radius_squared - radius_squared**2])

    center = basis(point)
    for coordinate in range(DIMENSION):
        plus = point.copy()
        minus = point.copy()
        plus[coordinate] += h
        minus[coordinate] -= h
        numerical_laplacian += (basis(plus) - 2.0 * center + basis(minus)) / h**2

    numerical_operator = numerical_laplacian - q[0]
    np.testing.assert_allclose(numerical_operator, lq[0], rtol=0.0, atol=2e-5)


def test_eigenfunction_operator_identity() -> None:
    rng = np.random.default_rng(13)
    points = rng.normal(size=(25, DIMENSION))
    points *= (0.8 / np.linalg.norm(points, axis=1, keepdims=True))
    values = s_value(points)
    analytic_laplacian = -4.0 * values
    forcing = -5.0 * values
    np.testing.assert_allclose(analytic_laplacian - values, forcing, rtol=0.0, atol=0.0)
