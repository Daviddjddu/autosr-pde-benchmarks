import numpy as np

from evaluate_ansatz import (
    DOMAIN,
    normalized_phi,
    oscillator_basis_energy,
    phase_parts,
)


def test_phase_derivatives_match_finite_differences() -> None:
    x = np.linspace(-2.0, 2.0, 101)
    params = np.array([0.00764112, -0.000254019])
    step = 1e-5
    phase, first, second = phase_parts("wkb_fixed_scale", params, x)
    phase_plus = phase_parts("wkb_fixed_scale", params, x + step)[0]
    phase_minus = phase_parts("wkb_fixed_scale", params, x - step)[0]
    assert np.max(np.abs(first - (phase_plus - phase_minus) / (2 * step))) < 2e-9
    second_step = 1e-4
    phase_plus = phase_parts("wkb_fixed_scale", params, x + second_step)[0]
    phase_minus = phase_parts("wkb_fixed_scale", params, x - second_step)[0]
    finite_second = (phase_plus - 2 * phase + phase_minus) / second_step**2
    assert np.max(np.abs(second - finite_second)) < 3e-7


def test_normalization_and_spectral_convergence() -> None:
    x = np.linspace(-DOMAIN, DOMAIN, 24001)
    phi = normalized_phi("wkb_fixed_scale", np.array([0.00764112, -0.000254019]), x)
    assert abs(np.trapezoid(phi**2, x) - 1.0) < 1e-13
    assert abs(oscillator_basis_energy(40) - oscillator_basis_energy(80)) < 3e-13
