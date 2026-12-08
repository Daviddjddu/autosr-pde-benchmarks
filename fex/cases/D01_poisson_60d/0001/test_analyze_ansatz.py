import numpy as np

from analyze_ansatz import (
    DIM,
    boundary_target,
    correction_laplacian_on_diagonal,
    evaluate_isotropic,
    sample_boundary,
)


def test_boundary_sampler_and_target() -> None:
    rng = np.random.default_rng(7)
    x = sample_boundary(rng, 200)
    assert x.shape == (200, DIM)
    assert np.all(np.max(np.abs(x), axis=1) == 1.0)
    assert np.allclose(boundary_target(x), 0.5 * np.sum(x**2, axis=1))


def test_exact_isotropic_solution_has_zero_residual() -> None:
    rng = np.random.default_rng(9)
    x = sample_boundary(rng, 300)
    pde_max, boundary_max = evaluate_isotropic(np.array([0.5, 0.0]), x)
    assert pde_max == 0.0
    assert boundary_max == 0.0


def test_correction_laplacian_at_origin() -> None:
    value = correction_laplacian_on_diagonal(np.array([0.0]))
    assert value[0] == -2.0 * DIM
