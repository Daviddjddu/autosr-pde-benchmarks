"""Unit checks for the analytical identities used by the ansatz analysis."""

import numpy as np

from analyze_ansatz import DIM, C, fields, normalization_series, relative_operator


def test_boltzmann_candidate_has_zero_pointwise_residual() -> None:
    rng = np.random.default_rng(1234)
    x = rng.uniform(0.0, 2.0 * np.pi, size=(100, DIM))
    _, _, grad_v_sq, lap_v, _ = fields(x)
    np.testing.assert_array_equal(relative_operator(1.0, grad_v_sq, lap_v), 0.0)


def test_analytic_laplacian_of_potential() -> None:
    rng = np.random.default_rng(5678)
    x = rng.uniform(0.0, 2.0 * np.pi, size=(20, DIM))
    _, v0, _, lap_v, _ = fields(x)
    step = 1e-4
    lap_fd = np.zeros(len(x))
    for axis in range(DIM):
        xp = x.copy()
        xm = x.copy()
        xp[:, axis] += step
        xm[:, axis] -= step
        _, vp, _, _, _ = fields(xp)
        _, vm, _, _, _ = fields(xm)
        lap_fd += (vp - 2.0 * v0 + vm) / step**2
    np.testing.assert_allclose(lap_v, lap_fd, atol=2e-7, rtol=2e-7)


def test_normalization_series_is_converged_and_positive() -> None:
    z_20, _ = normalization_series(20)
    z_30, _ = normalization_series(30)
    assert z_30 > 0.0
    assert abs(z_30 - z_20) < 1e-14
    assert C.shape == (DIM,)
