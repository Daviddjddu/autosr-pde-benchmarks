import numpy as np

from evaluate_ansatz import MU, candidate_pde, candidate_u, exact_u, forcing, in_domain


def test_domain_excludes_holes_and_square_boundary() -> None:
    points = np.array([[0.0, 0.0], [-0.5, -0.5], [1.0, 0.0], [0.9, 0.9]])
    assert in_domain(points).tolist() == [True, False, False, True]


def test_exact_ansatz_matches_pde_and_trace() -> None:
    points = np.array([[0.13, -0.27], [-0.81, 0.37], [0.0, 0.0]])
    np.testing.assert_allclose(candidate_pde(points, 1.0, MU, MU), forcing(points))
    np.testing.assert_allclose(candidate_u(points, 1.0, MU, MU), exact_u(points))
