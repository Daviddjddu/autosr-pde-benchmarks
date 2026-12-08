import numpy as np
from scipy.special import mathieu_a

from analyze_ansatz import ground_coefficients, hamiltonian, rayleigh_and_residual


def test_hamiltonian_couplings() -> None:
    a = 0.18
    h = hamiltonian(a, 4)
    assert h[0, 1] == a / np.sqrt(2.0)
    assert h[1, 2] == a / 2.0
    assert np.allclose(h, h.T)
    assert np.allclose(np.diag(h), np.arange(5) ** 2)


def test_spectral_eigenvalue_matches_mathieu_characteristic() -> None:
    for a in (0.025, 0.13, 0.18):
        value, _ = ground_coefficients(a, 30)
        assert abs(value - mathieu_a(0, 2.0 * a) / 4.0) < 2e-13


def test_truncated_state_is_normalized_and_converges() -> None:
    a = 0.18
    value3, g3 = ground_coefficients(a, 3)
    value8, g8 = ground_coefficients(a, 8)
    check3, residual3 = rayleigh_and_residual(a, g3)
    check8, residual8 = rayleigh_and_residual(a, g8)
    assert abs(np.linalg.norm(g3) - 1.0) < 1e-14
    assert abs(value3 - check3) < 1e-14
    assert abs(value8 - check8) < 1e-14
    assert value8 <= value3
    assert residual8 < residual3
