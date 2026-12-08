"""Unit checks for the analytic cancellation used in the proposed ansatz."""

import numpy as np

from analyze_ansatz import (
    FORCING_CONSTANT,
    TRACE_A,
    D,
    exact_residual,
    forcing,
)


def test_trace_of_diffusion() -> None:
    assert np.isclose(TRACE_A, (2 * D - 1) * 0.2**2)


def test_quadratic_candidate_has_zero_residual() -> None:
    x = np.array([[0.0] * D, [1.0] * D, list(range(D))], dtype=float)
    assert np.max(np.abs(exact_residual(x))) < 1.0e-12


def test_forcing_at_origin_is_constant_part() -> None:
    assert forcing(np.zeros((1, D)))[0] == FORCING_CONSTANT
