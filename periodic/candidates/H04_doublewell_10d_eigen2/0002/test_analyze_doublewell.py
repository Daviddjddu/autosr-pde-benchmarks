"""Regression tests for the one-dimensional spectral building blocks."""

import numpy as np

from analyze_doublewell import A_STRONG, A_WEAK, mode, product_metrics


def test_fourier_modes_are_normalized_and_residual_small() -> None:
    n_s, strong_odd, _ = mode(A_STRONG, 20, 1)
    n_w, weak_ground, _ = mode(A_WEAK, 20, 0)
    assert np.isclose(np.vdot(strong_odd, strong_odd), 1.0)
    assert np.isclose(np.vdot(weak_ground, weak_ground), 1.0)
    energy, residual = product_metrics(
        [(A_STRONG, n_s, strong_odd)] + [(A_WEAK, n_w, weak_ground)] * 9
    )
    assert np.isclose(energy, 0.1410654271986565, atol=1e-13)
    assert residual < 1e-11


def test_strong_coordinate_has_lowest_excitation_gap() -> None:
    _, _, strong_ground = mode(A_STRONG, 20, 0)
    _, _, strong_odd = mode(A_STRONG, 20, 1)
    _, _, weak_ground = mode(A_WEAK, 20, 0)
    _, _, weak_odd = mode(A_WEAK, 20, 1)
    assert strong_odd - strong_ground < weak_odd - weak_ground
