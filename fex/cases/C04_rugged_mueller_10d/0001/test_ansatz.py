"""Numerical checks for the reusable potential and selected ansatz implementation."""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np

import analyze_ansatz as aa
import test_physics_features as pf

ROOT = Path(__file__).resolve().parent
SELECTED = "quartic_plus_potential_and_rugged_correctors"


def selected_parameters() -> tuple[float, np.ndarray, list[tuple[int, int]], int]:
    data = json.loads((ROOT / "physics_feature_parameters.json").read_text())["parameters"][SELECTED]
    return (
        float(data["log_c"]),
        np.asarray(data["coefficients"]),
        [tuple(x) for x in data["modes"]],
        int(data["physical_count"]),
    )


def test_analytic_potential_gradient() -> None:
    rng = np.random.default_rng(4)
    s = rng.uniform(aa.S0, aa.S1, 30)
    u = rng.uniform(aa.U0, aa.U1, 30)
    h = 1e-6
    numeric_s = (aa.potential(s + h, u) - aa.potential(s - h, u)) / (2 * h)
    numeric_u = (aa.potential(s, u + h) - aa.potential(s, u - h)) / (2 * h)
    analytic_s, analytic_u = aa.grad_potential(s, u)
    np.testing.assert_allclose(analytic_s, numeric_s, rtol=2e-7, atol=2e-6)
    np.testing.assert_allclose(analytic_u, numeric_u, rtol=2e-7, atol=2e-6)


def test_selected_ansatz_range_and_absorbing_limits() -> None:
    args = selected_parameters()
    rng = np.random.default_rng(5)
    s = rng.uniform(aa.S0, aa.S1, 5000)
    u = rng.uniform(aa.U0, aa.U1, 5000)
    da, db = aa.squared_distances(s, u)
    keep = (da > 0) & (db > 0)
    q = pf.predict(s[keep], u[keep], *args)
    assert np.all((q > 0) & (q < 1))

    theta = np.linspace(0, 2 * np.pi, 200, endpoint=False)
    eps = 1e-10
    qa = pf.predict(
        aa.CA[0] + (aa.RADIUS + eps) * np.cos(theta),
        aa.CA[1] + (aa.RADIUS + eps) * np.sin(theta),
        *args,
    )
    qb = pf.predict(
        aa.CB[0] + (aa.RADIUS + eps) * np.cos(theta),
        aa.CB[1] + (aa.RADIUS + eps) * np.sin(theta),
        *args,
    )
    assert np.max(qa) < 2e-9
    assert np.max(1 - qb) < 2e-9


def test_selected_ansatz_reflecting_edges() -> None:
    args = selected_parameters()
    h = 2e-6
    line = np.linspace(aa.U0 + 0.02, aa.U1 - 0.02, 100)
    left_plus = pf.predict(np.full_like(line, aa.S0 + h), line, *args)
    left_minus = pf.predict(np.full_like(line, aa.S0 - h), line, *args)
    right_plus = pf.predict(np.full_like(line, aa.S1 + h), line, *args)
    right_minus = pf.predict(np.full_like(line, aa.S1 - h), line, *args)
    assert np.max(np.abs((left_plus - left_minus) / (2 * h))) < 2e-6
    assert np.max(np.abs((right_plus - right_minus) / (2 * h))) < 2e-6

