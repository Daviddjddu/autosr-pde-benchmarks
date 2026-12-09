"""Small analytic regression tests for the oscillator ansatz calculations."""

import numpy as np

from analyze_ansatz import (
    D,
    gaussian_energy,
    gaussian_local_energy,
    radial_norm_constant,
)


def test_gaussian_rayleigh_minimum() -> None:
    assert D == 10
    assert np.isclose(gaussian_energy(1.0), 10.0, atol=1e-14)
    assert gaussian_energy(0.8) > 10.0
    assert gaussian_energy(1.2) > 10.0


def test_exact_gaussian_has_constant_local_energy() -> None:
    radii = np.array([0.0, 0.3, 1.7, 5.0])
    assert np.allclose(gaussian_local_energy(radii, 1.0), 10.0, atol=1e-14)


def test_normalization_constant() -> None:
    assert np.isclose(radial_norm_constant(1.0), np.pi ** (-5 / 2), atol=1e-12)
