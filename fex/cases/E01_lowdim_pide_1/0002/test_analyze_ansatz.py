import numpy as np

from analyze_ansatz import jump_coefficient, numerical_jump_power, residual_exact


def test_compensated_linear_mode_is_zero():
    assert abs(jump_coefficient(1.0)) < 1e-14
    assert abs(numerical_jump_power(1.0, 3.7)) < 1e-13


def test_exact_ansatz_residual_is_roundoff_scale():
    values = [residual_exact(t, x) for t in (0.0, 0.5, 1.0) for x in (1e-6, 1.0, 1e3)]
    assert np.max(np.abs(values)) < 1e-11


def test_quadrature_matches_power_formula():
    for p in (2.0, 3.0):
        x = 1.7
        observed = numerical_jump_power(p, x) / x**p
        assert abs(observed - jump_coefficient(p)) < 1e-13
