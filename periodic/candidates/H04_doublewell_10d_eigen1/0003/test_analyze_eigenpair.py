import itertools

import numpy as np

from analyze_eigenpair import cosine_hamiltonian, fourier_ground_state


def test_cosine_hamiltonian_has_correct_first_coupling() -> None:
    diagonal, off_diagonal = cosine_hamiltonian(1.5, 4)
    assert np.allclose(diagonal, [0.0, 4.0, 16.0, 36.0])
    assert np.isclose(off_diagonal[0], 1.5 / np.sqrt(2.0))
    assert np.allclose(off_diagonal[1:], 0.75)


def test_ground_energy_converges_monotonically_from_above() -> None:
    energies = [fourier_ground_state(1.5, n)[0] for n in [2, 3, 4, 8, 16]]
    assert all(left + 1e-12 >= right for left, right in itertools.pairwise(energies))
