"""Structural tests for the selected symbolic ansatz."""

from __future__ import annotations

import numpy as np

from validate_final import selected_record, symbolic_ansatz


def model():
    return symbolic_ansatz(selected_record()["parameters"])[-1]


def test_range_and_reflection_symmetry() -> None:
    rng = np.random.default_rng(7)
    s = rng.uniform(-3.0, 3.0, 1000)
    rho = rng.uniform(0.0, 30.0, 1000)
    u = (s**2 - 1.0) ** 2 + 0.3 * rho - 0.2
    keep = u > 1.0e-5
    q_plus = model()(s[keep], rho[keep])[0]
    q_minus = model()(-s[keep], rho[keep])[0]
    assert np.all((q_plus > 0.0) & (q_plus < 1.0))
    assert np.max(np.abs(q_plus + q_minus - 1.0)) < 2.0e-12


def test_target_boundary_limits() -> None:
    s = np.linspace(np.sqrt(1 - np.sqrt(0.2)) + 1.0e-5, np.sqrt(1 + np.sqrt(0.2)) - 1.0e-5, 100)
    epsilon = 1.0e-10
    rho = (0.2 + epsilon - (s**2 - 1.0) ** 2) / 0.3
    q_b = model()(s, rho)[0]
    q_a = model()(-s, rho)[0]
    assert np.max(q_a) < 1.0e-8
    assert np.max(1.0 - q_b) < 1.0e-8


def test_far_transverse_limit() -> None:
    s = np.linspace(-3.0, 3.0, 101)
    q = model()(s, np.full_like(s, 1.0e18))[0]
    assert np.max(np.abs(q - 0.5)) < 2.0e-6
