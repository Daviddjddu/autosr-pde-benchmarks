"""Tests for the analytic operator identities used by the ansatz analysis."""

import numpy as np

from analyze_ansatz import DIMENSION, cosine_sum, operator_q_cosine_sum


def test_exact_cosine_sum_solves_pde() -> None:
    rng = np.random.default_rng(9)
    x = rng.normal(size=(12, DIMENSION)) / 20.0
    operator_value = -5.0 * cosine_sum(x)
    forcing = -5.0 * np.cos(2.0 * x).sum(axis=1)
    np.testing.assert_allclose(operator_value, forcing, rtol=0.0, atol=0.0)


def test_q_cosine_operator_against_finite_differences() -> None:
    rng = np.random.default_rng(12)
    x = rng.normal(size=(2, DIMENSION))
    x /= 2.0 * np.linalg.norm(x, axis=1, keepdims=True)
    step = 2e-4

    def q_s(points: np.ndarray) -> np.ndarray:
        return (1.0 - np.square(points).sum(axis=1)) * cosine_sum(points)

    laplacian = np.zeros(x.shape[0])
    center = q_s(x)
    for coordinate in range(DIMENSION):
        offset = np.zeros_like(x)
        offset[:, coordinate] = step
        laplacian += (q_s(x + offset) - 2.0 * center + q_s(x - offset)) / step**2
    finite_difference = laplacian - center
    analytic = operator_q_cosine_sum(x)
    np.testing.assert_allclose(finite_difference, analytic, rtol=2e-7, atol=2e-4)
