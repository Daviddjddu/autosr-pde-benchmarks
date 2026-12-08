"""Numerical validation of an exact Gamma--normal mixture for the VG put PIDE.

All constants are fixed by problem.md.  The three numerical formulations are:
  1. adaptive integration of the Gamma mixture (reference);
  2. 32-node generalized Gauss--Laguerre quadrature;
  3. 128-node generalized Gauss--Laguerre quadrature.

Adaptive integration of the exact one-dimensional mixture is selected for
reported prices because the very-small-time Gamma law is sharply concentrated
at zero; fixed-order Laguerre rules then converge slowly.

The last section independently evaluates the stated compensated PIDE by finite
differences in time/space plus direct integration in the jump variable.
"""

from __future__ import annotations

from collections.abc import Callable
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.integrate import quad
from scipy.special import gammaln, ndtr, roots_genlaguerre

OUT = Path(__file__).resolve().parent
K, R, Q = 1.0 / 3.0, 0.05, 0.02
THETA, SIGMA, NU = -0.4, 0.4, 0.4
ROOT = np.sqrt(THETA**2 / SIGMA**4 + 2.0 / (SIGMA**2 * NU))
LAMBDA_P = ROOT - THETA / SIGMA**2
LAMBDA_N = ROOT + THETA / SIGMA**2
RAW_PSI_1 = -np.log(1.0 - THETA * NU - 0.5 * SIGMA**2 * NU) / NU
DRIFT = R - Q - RAW_PSI_1


def conditional_put(tau: float, spot: float, gamma_time: np.ndarray) -> np.ndarray:
    """Discount-undone Black--Scholes put conditional on VG clock gamma_time."""
    g = np.maximum(np.asarray(gamma_time, dtype=float), np.finfo(float).tiny)
    vol = SIGMA * np.sqrt(g)
    d2 = (np.log(K / spot) - DRIFT * tau - THETA * g) / vol
    d1 = d2 - vol
    return K * ndtr(d2) - spot * np.exp(DRIFT * tau + THETA * g + 0.5 * SIGMA**2 * g) * ndtr(d1)


def conditional_delta(tau: float, spot: float, gamma_time: np.ndarray) -> np.ndarray:
    """Spot derivative of ``conditional_put``; it is non-positive."""
    g = np.maximum(np.asarray(gamma_time, dtype=float), np.finfo(float).tiny)
    vol = SIGMA * np.sqrt(g)
    d2 = (np.log(K / spot) - DRIFT * tau - THETA * g) / vol
    d1 = d2 - vol
    return -np.exp(DRIFT * tau + THETA * g + 0.5 * SIGMA**2 * g) * ndtr(d1)


def put_laguerre(tau: float, spot: float, nodes: int = 128) -> float:
    """Exact mixture evaluated by generalized Gauss--Laguerre quadrature."""
    if tau == 0.0:
        return max(K - spot, 0.0)
    if spot == 0.0:
        return K * np.exp(-R * tau)
    shape = tau / NU
    x, w = roots_genlaguerre(nodes, shape - 1.0)
    expectation = np.dot(w, conditional_put(tau, spot, NU * x)) / np.exp(gammaln(shape))
    return float(np.exp(-R * tau) * expectation)


def gamma_clock_expectation(tau: float, integrand: Callable[[float], float]) -> float:
    """E[integrand(G)] for G~Gamma(tau/nu, scale=nu), with a weighted origin."""
    shape = tau / NU

    def head(u: float) -> float:
        return float(np.exp(-u) * integrand(NU * u))

    def tail(u: float) -> float:
        return float(np.exp(-u + (shape - 1.0) * np.log(u)) * integrand(NU * u))

    head_value, head_error = quad(
        head,
        0.0,
        1.0,
        weight="alg",
        wvar=(shape - 1.0, 0.0),
        epsabs=1e-10,
        epsrel=1e-10,
        limit=300,
    )
    tail_value, tail_error = quad(tail, 1.0, np.inf, epsabs=1e-10, epsrel=1e-10, limit=300)
    normalization = np.exp(gammaln(shape))
    error = (head_error + tail_error) / normalization
    if error > 2e-8:
        raise RuntimeError(f"Gamma-clock integration did not converge: estimated error {error}")
    return float((head_value + tail_value) / normalization)


def put_adaptive(tau: float, spot: float) -> float:
    """Reference evaluation of the exact Gamma mixture."""
    if tau == 0.0:
        return max(K - spot, 0.0)
    if spot == 0.0:
        return K * np.exp(-R * tau)

    expectation = gamma_clock_expectation(
        tau, lambda gamma_time: conditional_put(tau, spot, np.array([gamma_time]))[0]
    )
    return float(np.exp(-R * tau) * expectation)


def put_delta_adaptive(tau: float, spot: float) -> float:
    """Analytic delta, integrated over the same Gamma clock quantile."""
    expectation = gamma_clock_expectation(
        tau, lambda gamma_time: conditional_delta(tau, spot, np.array([gamma_time]))[0]
    )
    return float(np.exp(-R * tau) * expectation)


def price_method_comparison() -> pd.DataFrame:
    rows = []
    for tau in (0.01, 0.05, 0.2, 0.75, 2.0):
        for spot in (0.03, 0.12, K, 0.55, 1.2):
            reference = put_adaptive(tau, spot)
            low = put_laguerre(tau, spot, 32)
            high = put_laguerre(tau, spot, 128)
            rows.append(
                {
                    "tau": tau,
                    "S": spot,
                    "adaptive_reference": reference,
                    "laguerre_32": low,
                    "laguerre_128": high,
                    "abs_error_32": abs(low - reference),
                    "abs_error_128": abs(high - reference),
                }
            )
    return pd.DataFrame(rows)


def constraint_table() -> pd.DataFrame:
    rows = []
    grid = np.linspace(0.002, 1.5, 301)
    for tau in (0.01, 0.1, 0.5, 1.0, 2.0):
        values = np.array([put_adaptive(tau, s) for s in grid])
        deltas = np.array([put_delta_adaptive(tau, s) for s in grid])
        upper = K * np.exp(-R * tau)
        rows.append(
            {
                "tau": tau,
                "min_value": values.min(),
                "max_value": values.max(),
                "upper_bound": upper,
                "max_upper_violation": max(0.0, (values - upper).max()),
                "largest_analytic_delta": deltas.max(),
                "smallest_delta_increment": np.diff(deltas).min(),
                "V_at_S_0.002": values[0],
                "boundary_target": upper,
                "V_at_S_1.5": values[-1],
            }
        )
    return pd.DataFrame(rows)


def numerical_pide_residual(tau: float, spot: float) -> dict[str, float]:
    """Independent direct check of R = V_tau-I-(r-q)S V_S+rV."""
    ht = 2e-4
    hs = spot * 2e-4
    v = put_laguerre(tau, spot, 192)
    vt = (put_laguerre(tau + ht, spot, 192) - put_laguerre(tau - ht, spot, 192)) / (2.0 * ht)
    vs = (put_laguerre(tau, spot + hs, 192) - put_laguerre(tau, spot - hs, 192)) / (2.0 * hs)

    def positive_integrand(y: float) -> float:
        bracket = put_laguerre(tau, spot * np.exp(y), 192) - v - spot * np.expm1(y) * vs
        return bracket * np.exp(-LAMBDA_P * y) / (NU * y)

    def negative_integrand(z: float) -> float:
        bracket = put_laguerre(tau, spot * np.exp(-z), 192) - v - spot * np.expm1(-z) * vs
        return bracket * np.exp(-LAMBDA_N * z) / (NU * z)

    # The omitted (0, 1e-3) contribution is O(1e-6) or smaller because
    # compensation makes the integrand O(|y|) at the origin.
    integral = quad(positive_integrand, 1e-3, 20.0, epsabs=2e-7, limit=150)[0]
    integral += quad(negative_integrand, 1e-3, 20.0, epsabs=2e-7, limit=150)[0]
    residual = vt - integral - (R - Q) * spot * vs + R * v
    return {"tau": tau, "S": spot, "V": v, "V_tau": vt, "V_S": vs, "I": integral, "residual": residual}


def make_plots(comparison: pd.DataFrame) -> None:
    fig, ax = plt.subplots(figsize=(7.0, 4.5))
    grid = np.geomspace(1e-4, 2.0, 250)
    for tau in (0.01, 0.1, 0.5, 1.0, 2.0):
        ax.plot(grid, [put_adaptive(tau, s) for s in grid], label=fr"$\tau={tau:g}$")
    ax.set(xscale="log", xlabel="spot $S$", ylabel="put value $V(\\tau,S)$", title="VG put mixture: decreasing, convex price curves")
    ax.legend(ncol=2)
    fig.tight_layout()
    fig.savefig(OUT / "vg_price_curves.png", dpi=160)
    plt.close(fig)

    fig, ax = plt.subplots(figsize=(6.7, 4.2))
    ax.semilogy(comparison.index + 1, comparison["abs_error_32"], "o", label="32 nodes")
    ax.semilogy(comparison.index + 1, comparison["abs_error_128"], "o", label="128 nodes")
    ax.set(xlabel="25 test cases", ylabel="absolute error vs adaptive integral", title="Gamma-mixture quadrature convergence")
    ax.legend()
    fig.tight_layout()
    fig.savefig(OUT / "vg_method_errors.png", dpi=160)
    plt.close(fig)


def main() -> None:
    comparison = price_method_comparison()
    constraints = constraint_table()
    residuals = pd.DataFrame(
        [numerical_pide_residual(tau, spot) for tau, spot in ((0.1, 0.12), (0.5, K), (1.0, 0.55), (1.8, 0.25))]
    )
    comparison.to_csv(OUT / "vg_method_comparison.csv", index=False)
    constraints.to_csv(OUT / "vg_constraint_table.csv", index=False)
    residuals.to_csv(OUT / "vg_pide_residuals.csv", index=False)
    make_plots(comparison)
    print(f"lambda_p={LAMBDA_P:.12g}, lambda_n={LAMBDA_N:.12g}")
    print(f"psi_raw(1)={RAW_PSI_1:.12g}, log drift={DRIFT:.12g}")
    print("max errors:", comparison[["abs_error_32", "abs_error_128"]].max().to_dict())
    print("max |PIDE residual|:", residuals.residual.abs().max())
    print(constraints.to_string(index=False))


if __name__ == "__main__":
    main()
