"""Exact-identity tests for the proposed ansatz."""

import numpy as np

from analyze_ansatz import TARGET_MEAN, D, mean_u, residual


def test_exact_ansatz_satisfies_pde_at_deterministic_points() -> None:
    index = np.arange(11 * D, dtype=float).reshape(11, D)
    x = 0.99 * np.sin(index * np.sqrt(2.0))
    params = np.array([np.log(1.0 / 3.0), 1.0])
    raw, normalized, _ = residual(params, x, enriched=False)
    assert np.max(np.abs(raw)) < 5e-15
    assert np.max(np.abs(normalized)) < 5e-15


def test_exact_ansatz_has_required_mean() -> None:
    params = np.array([np.log(1.0 / 3.0), 1.0])
    assert abs(mean_u(params, enriched=False) - TARGET_MEAN) < 1e-14


def test_enriched_ansatz_reduces_to_exact_when_q_coefficient_is_zero() -> None:
    x = np.linspace(-1.0, 1.0, 7 * D).reshape(7, D)
    params = np.array([np.log(1.0 / 3.0), 1.0, 0.0])
    raw, _, _ = residual(params, x, enriched=True)
    assert np.max(np.abs(raw)) < 5e-15
