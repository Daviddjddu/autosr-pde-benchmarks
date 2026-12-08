import numpy as np

from spectral_model import apply_hamiltonian, from_conventional, ground_state


def test_zero_potential_ground_state() -> None:
    value, coefficients = ground_state(0.0, 8)
    assert value == 0.0
    np.testing.assert_allclose(coefficients, [1.0, 0, 0, 0, 0, 0, 0, 0])


def test_ground_state_residual_is_small() -> None:
    value, coefficients = ground_state(0.18, 24)
    residual = apply_hamiltonian(0.18, coefficients) - value * np.pad(
        coefficients, (0, 1)
    )
    assert np.linalg.norm(residual) < 1e-13


def test_conventional_normalization() -> None:
    coefficients = from_conventional([1.0, -0.2, 0.01])
    np.testing.assert_allclose(np.linalg.norm(coefficients), 1.0, atol=1e-15)
