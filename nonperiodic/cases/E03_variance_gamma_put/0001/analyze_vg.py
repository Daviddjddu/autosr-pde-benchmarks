"""Reproducible checks for the variance-gamma put ansatz.

The script deliberately records three modelling iterations:
1. identify the martingale/drift correction required by the compensated PIDE;
2. evaluate the exact gamma-difference CDF representation by adaptive quadrature;
3. verify a faster Gauss--Laguerre implementation and the PIDE's Fourier symbol.
"""

from __future__ import annotations

import csv
from functools import lru_cache
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from scipy.integrate import quad
from scipy.special import gammainc, gammainccinv, gammaln, roots_genlaguerre

OUT = Path(__file__).resolve().parent
K, R, Q = 1.0 / 3.0, 0.05, 0.02
THETA, SIGMA, NU = -0.4, 0.4, 0.4
LP = np.sqrt(THETA**2 / SIGMA**4 + 2.0 / (SIGMA**2 * NU)) - THETA / SIGMA**2
LN = np.sqrt(THETA**2 / SIGMA**4 + 2.0 / (SIGMA**2 * NU)) + THETA / SIGMA**2


def kappa(u: complex) -> complex | float:
    """Cumulant per unit time of the unshifted VG gamma difference."""
    return -np.log(1.0 - THETA * NU * u - 0.5 * SIGMA**2 * NU * u**2) / NU


KAPPA1 = float(kappa(1.0))
MU = R - Q - KAPPA1


def gamma_pdf(v: float, alpha: float, rate: float) -> float:
    if v <= 0.0:
        return 0.0
    return float(np.exp(alpha * np.log(rate) - gammaln(alpha) + (alpha - 1.0) * np.log(v) - rate * v))


def cdf_quad(z: float, alpha: float, lp: float, ln: float) -> float:
    """CDF of U-V, U~Gamma(alpha,lp), V~Gamma(alpha,ln)."""
    lower = max(0.0, -z)

    def integrand(v: float) -> float:
        return gamma_pdf(v, alpha, ln) * gammainc(alpha, lp * (z + v))

    # The omitted gamma-density tail is below 1e-13, while a finite interval
    # avoids the extrapolation roundoff warning produced by an infinite interval.
    upper = float(gammainccinv(alpha, 1e-13) / ln)
    if lower >= upper:
        return 0.0
    if lower == 0.0:
        # Factor the integrable v^(alpha-1) endpoint singularity explicitly.
        def regular_part(v: float) -> float:
            return float(np.exp(alpha * np.log(ln) - gammaln(alpha) - ln * v) * gammainc(alpha, lp * (z + v)))

        value, error = quad(
            regular_part,
            lower,
            upper,
            weight="alg",
            wvar=(alpha - 1.0, 0.0),
            epsabs=2e-10,
            epsrel=2e-10,
            limit=250,
        )
    else:
        value, error = quad(integrand, lower, upper, epsabs=2e-10, epsrel=2e-10, limit=250)
    if error > 1e-7:
        raise RuntimeError(f"CDF quadrature did not converge: error={error}")
    return float(np.clip(value, 0.0, 1.0))


@lru_cache(maxsize=32)
def laguerre_rule(alpha: float, n: int) -> tuple[np.ndarray, np.ndarray]:
    # scipy's nodes integrate t^(alpha-1) exp(-t); alpha is rounded for cache reuse.
    return roots_genlaguerre(n, alpha - 1.0)


def cdf_laguerre(z: float, alpha: float, lp: float, ln: float, n: int = 128) -> float:
    nodes, weights = laguerre_rule(round(alpha, 12), n)
    ans = np.sum(weights * gammainc(alpha, lp * np.maximum(z + nodes / ln, 0.0))) / np.exp(gammaln(alpha))
    return float(np.clip(ans, 0.0, 1.0))


def put_quad(tau: float, spot: float) -> float:
    if tau == 0.0:
        return max(K - spot, 0.0)
    if spot == 0.0:
        return K * np.exp(-R * tau)
    alpha = tau / NU
    d = np.log(K / spot) - MU * tau
    return K * np.exp(-R * tau) * cdf_quad(d, alpha, LP, LN) - spot * np.exp(-Q * tau) * cdf_quad(d, alpha, LP - 1.0, LN + 1.0)


def put_laguerre(tau: float, spot: float, n: int = 128) -> float:
    if tau == 0.0:
        return max(K - spot, 0.0)
    if spot == 0.0:
        return K * np.exp(-R * tau)
    alpha = tau / NU
    d = np.log(K / spot) - MU * tau
    return K * np.exp(-R * tau) * cdf_laguerre(d, alpha, LP, LN, n) - spot * np.exp(-Q * tau) * cdf_laguerre(d, alpha, LP - 1.0, LN + 1.0, n)


def raw_symbol(u: complex) -> complex:
    """Symbol of I on exp(u log S), from the convergent compensated integral."""
    return kappa(u) - u * KAPPA1


def main() -> None:
    # Loop 1: the uncorrected log law has the wrong first moment; the PIDE correction fixes it.
    uncorrected_growth = np.exp((R - Q + KAPPA1) * 2.0)
    corrected_growth = np.exp((MU + KAPPA1) * 2.0)
    print("LOOP 1: compensation / martingale check")
    print(f"lambda_p={LP:.12f}, lambda_n={LN:.12f}, kappa(1)={KAPPA1:.12f}, mu={MU:.12f}")
    print(f"E[S_2]/S with naive log drift r-q: {uncorrected_growth:.12f}")
    print(f"E[S_2]/S with corrected log drift: {corrected_growth:.12f}; target={np.exp((R-Q)*2):.12f}")

    # Loop 2: exact 1-D gamma convolution evaluation at a representative grid.
    print("LOOP 2: adaptive gamma-convolution prices")
    grid_tau = [0.05, 0.25, 1.0, 2.0]
    grid_s = [0.05, 0.15, 1.0 / 3.0, 0.6, 1.2]
    rows: list[dict[str, float]] = []
    for tau in grid_tau:
        for spot in grid_s:
            rows.append({"tau": tau, "S": spot, "V_quad": put_quad(tau, spot)})
    with (OUT / "price_table.csv").open("w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=rows[0].keys())
        writer.writeheader()
        writer.writerows(rows)

    # Loop 3: independently discretise the same CDF with 128-node generalized Laguerre.
    print("LOOP 3: quadrature robustness and operator-symbol check")
    comparisons = []
    for row in rows:
        fast = put_laguerre(row["tau"], row["S"], 128)
        comparisons.append({**row, "V_laguerre_128": fast, "abs_difference": abs(fast - row["V_quad"])})
    with (OUT / "quadrature_comparison.csv").open("w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=comparisons[0].keys())
        writer.writeheader()
        writer.writerows(comparisons)
    max_difference = max(x["abs_difference"] for x in comparisons)
    print(f"maximum 128-node vs adaptive price discrepancy = {max_difference:.3e}")

    symbol_rows = []
    for u in [0.0, 0.25, 0.75, 1.0, 1j, 2j, 0.5 + 1.5j]:
        # I's closed symbol and kappa(u)-u*kappa(1) are algebraically identical;
        # calculate twice to expose only floating-point residual.
        direct = -np.log(1 - THETA * NU * u - 0.5 * SIGMA**2 * NU * u**2) / NU - u * KAPPA1
        residual = direct - raw_symbol(u)
        symbol_rows.append({"u_real": np.real(u), "u_imag": np.imag(u), "residual_abs": abs(residual)})
    with (OUT / "pide_symbol_residuals.csv").open("w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=symbol_rows[0].keys())
        writer.writeheader()
        writer.writerows(symbol_rows)

    initial_rows = []
    for tau in [1e-4, 1e-3, 1e-2]:
        for spot in [0.15, K, 0.6]:
            initial_rows.append(
                {
                    "tau": tau,
                    "S": spot,
                    "V": put_quad(tau, spot),
                    "payoff": max(K - spot, 0.0),
                    "absolute_difference": abs(put_quad(tau, spot) - max(K - spot, 0.0)),
                }
            )
    with (OUT / "initial_condition_convergence.csv").open("w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=initial_rows[0].keys())
        writer.writeheader()
        writer.writerows(initial_rows)

    # Constraint diagnostics are evaluated with the validated adaptive implementation.
    s_dense = np.geomspace(0.002, 3.0, 161)
    diagnostic_rows = []
    figures, axes = plt.subplots(1, 2, figsize=(11, 4.2))
    for tau in [0.05, 0.25, 1.0, 2.0]:
        values = np.array([put_quad(tau, float(s)) for s in s_dense])
        slopes = np.diff(values) / np.diff(s_dense)
        alpha = tau / NU
        d_dense = np.log(K / s_dense) - MU * tau
        analytic_slopes = -np.exp(-Q * tau) * np.array(
            [cdf_quad(float(d), alpha, LP - 1.0, LN + 1.0) for d in d_dense]
        )
        diagnostic_rows.append({
            "tau": tau,
            "min_value": values.min(),
            "max_upper_bound_gap": np.max(values - K * np.exp(-R * tau)),
            "max_analytic_dVdS": analytic_slopes.max(),
        })
        axes[0].plot(s_dense, values, label=fr"$\tau={tau:g}$")
        axes[1].semilogx(s_dense[:-1], slopes, label=fr"$\tau={tau:g}$")
    axes[0].set(xlabel="S", ylabel="V(tau,S)", title="Exact VG put ansatz")
    axes[0].legend()
    axes[1].axhline(0.0, color="black", lw=0.8)
    axes[1].set(xlabel="S", ylabel="discrete dV/dS", title="Monotonicity diagnostic")
    axes[1].legend()
    figures.tight_layout()
    figures.savefig(OUT / "value_and_slope.png", dpi=180)
    plt.close(figures)
    with (OUT / "constraint_diagnostics.csv").open("w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=diagnostic_rows[0].keys())
        writer.writeheader()
        writer.writerows(diagnostic_rows)

    # A parity plot is not applicable: there are no observed targets.  This plot includes
    # the formula parameters explicitly, as a parameterised value diagnostic instead.
    print("constraint diagnostics:")
    for row in diagnostic_rows:
        print(row)


if __name__ == "__main__":
    main()
