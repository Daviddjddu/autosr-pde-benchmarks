import numpy as np
from scipy.special import mathieu_a

from analyze_ansatz import ground, residual_norm


def test_fourier_ground_energy_matches_mathieu_characteristic_value():
    for amplitude in (0.02, 0.15, 0.2):
        energy, _, _ = ground(amplitude, 20)
        assert abs(energy - mathieu_a(0, 2 * amplitude) / 4) < 1e-13


def test_galerkin_residual_decreases_when_second_harmonic_is_added():
    amplitude = 0.19
    e1, c1, n1 = ground(amplitude, 1)
    e2, c2, n2 = ground(amplitude, 2)
    assert residual_norm(amplitude, e2, c2, n2) < residual_norm(amplitude, e1, c1, n1)


def test_zero_potential_has_constant_normalized_ground_state():
    energy, coefficients, modes = ground(0.0, 3)
    assert energy == 0.0
    assert np.isclose(coefficients[np.where(modes == 0)[0][0]], 1.0)
