import numpy as np

from analyze_ansatz import (
    D,
    gaussian_moments,
    local_energy,
    rayleigh_energy,
    rms_eigen_residual,
)


def test_exact_gaussian_is_eigenfunction() -> None:
    assert D == 10
    assert local_energy(1.0, np.array([0.0, 2.0, 100.0])).tolist() == [10.0, 10.0, 10.0]
    assert rayleigh_energy(1.0) == 10.0
    assert rms_eigen_residual(1.0) == 0.0


def test_gaussian_radial_moments() -> None:
    mean, variance = gaussian_moments(1.0)
    assert mean == 5.0
    assert variance == 5.0
