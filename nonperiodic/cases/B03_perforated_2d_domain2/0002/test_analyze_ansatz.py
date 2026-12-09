"""Focused tests for domain construction and analytic operator formulas."""

import numpy as np

from analyze_ansatz import (
    HOLES,
    MU,
    domain_mask,
    general_minus_laplacian,
    general_u,
    target,
)


def test_target_satisfies_analytic_pde() -> None:
    x = np.array([-0.83, -0.11, 0.17, 0.79])
    y = np.array([0.71, -0.42, 0.31, -0.76])
    params = np.array([1.0, MU, MU, 0.0, 0.0, 0.0])
    assert np.allclose(general_u(params, x, y), target(x, y), atol=1e-14)
    assert np.allclose(general_minus_laplacian(params, x, y), 2 * MU**2 * target(x, y), atol=1e-11)


def test_hole_centers_are_excluded() -> None:
    x = np.array([hole.cx for hole in HOLES])
    y = np.array([hole.cy for hole in HOLES])
    assert not np.any(domain_mask(x, y))


def test_known_exterior_point_is_in_domain() -> None:
    assert domain_mask(np.array([-0.95]), np.array([0.95])).item()
