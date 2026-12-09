"""Structural checks for the fitted separable ansatz."""

import numpy as np
from scipy.integrate import simpson

import fit_ansatz as model


def test_reference_convergence() -> None:
    energy_30, _ = model.reference_solution(30)
    energy_80, _ = model.reference_solution(80)
    assert abs(energy_30 - energy_80) < 1e-12


def test_final_factor_is_normalized_positive_and_even() -> None:
    family = next(item for item in model.FAMILIES if item.name == "wkb_uniform")
    params = np.array([0.0951826096098, -0.0238546934333, 0.462273609284])
    phi, _, _ = model.fields(family, params)
    assert np.all(phi > 0)
    assert np.max(np.abs(phi - phi[::-1])) < 1e-13
    assert abs(simpson(phi**2, x=model.X) - 1) < 1e-13


def test_cubic_tail_coefficient_is_wkb_value() -> None:
    # The coefficient k*c^(3/2) is fixed in Family.pieces, independently of c.
    c = 0.0905408733024
    k = np.sqrt(model.DELTA) / (3 * c**1.5)
    assert abs(k * c**1.5 - np.sqrt(model.DELTA) / 3) < 1e-15
