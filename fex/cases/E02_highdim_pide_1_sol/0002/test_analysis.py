import numpy as np
import sympy as sp

import analysis


def test_forcing_decomposition() -> None:
    assert analysis.F == analysis.THETA**2 + analysis.LAMBDA * (
        analysis.M**2 + analysis.S**2
    )


def test_compensated_increment_identity_at_moderate_scale() -> None:
    rng = np.random.default_rng(7)
    x = rng.normal(size=(20, analysis.D))
    z = rng.normal(analysis.M, analysis.S, size=(20, analysis.D))
    direct = analysis.compensated_increment_direct(x, z)
    stable = analysis.compensated_increment_stable(z)
    np.testing.assert_allclose(direct, stable, rtol=1e-12, atol=1e-12)


def test_exact_radial_residual_is_zero() -> None:
    t = sp.symbols("t", real=True)
    residual = analysis.symbolic_radial_residual()
    exact = residual.subs(
        {
            sp.Function("a")(t): 1,
            sp.diff(sp.Function("a")(t), t): 0,
            sp.Function("b")(t): 0,
            sp.diff(sp.Function("b")(t), t): 0,
        }
    )
    assert sp.simplify(exact) == 0
