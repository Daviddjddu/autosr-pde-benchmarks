import numpy as np

from common import ansatz, grad_potential, potential


def test_analytic_potential_gradient() -> None:
    s = np.array([-1.1, -0.2, 0.7])
    t = np.array([0.2, 1.0, 1.7])
    h = 1e-6
    vs, vt = grad_potential(s, t)
    numeric_s = (potential(s + h, t) - potential(s - h, t)) / (2 * h)
    numeric_t = (potential(s, t + h) - potential(s, t - h)) / (2 * h)
    np.testing.assert_allclose(vs, numeric_s, rtol=2e-7, atol=2e-6)
    np.testing.assert_allclose(vt, numeric_t, rtol=2e-7, atol=2e-6)


def test_ansatz_range_and_reflecting_edges() -> None:
    rng = np.random.default_rng(20261018)
    coeff = rng.normal(size=15)
    s = rng.uniform(-1.5, 1.0, 1000)
    t = rng.uniform(-0.5, 2.0, 1000)
    q = ansatz(s, t, coeff, 4)
    assert np.all((q >= 0.0) & (q <= 1.0))
    h = 1e-5
    line = np.linspace(-0.5, 2.0, 301)
    deriv = (ansatz(-1.5 + h, line, coeff, 4) - ansatz(-1.5 - h, line, coeff, 4)) / (2 * h)
    assert np.max(np.abs(deriv)) < 1e-9
