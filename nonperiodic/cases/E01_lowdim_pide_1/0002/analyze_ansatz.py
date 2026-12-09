"""Reproducible diagnostics for the compensated multiplicative-jump PIDE.

The three candidate families are intentionally nested:
  1. u=a(t)x;
  2. u=a(t)x+b(t);
  3. u=x+c(t)x^2.
For each, the terminal condition and PIDE reduce to scalar ODEs.  Numerical
Gauss--Hermite quadrature independently checks the jump-operator formulas.
"""

from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from numpy.polynomial.hermite import hermgauss

LAMBDA = 0.3
MEAN = 0.4
STD = 0.25
OUT = Path(__file__).parent


def gh_expectation(function, n=80):
    """E[function(Z)] for Z ~ N(MEAN, STD**2), using Gauss--Hermite nodes."""
    nodes, weights = hermgauss(n)
    z = MEAN + np.sqrt(2.0) * STD * nodes
    return float(np.dot(weights, function(z)) / np.sqrt(np.pi))


def moment(q):
    """Analytic E[exp(q Z)]."""
    return float(np.exp(q * MEAN + 0.5 * q**2 * STD**2))


def jump_coefficient(p):
    """I[x**p]/x**p for a multiplicative compensated jump."""
    return LAMBDA * (moment(p) - 1.0 - p * (moment(1.0) - 1.0))


def numerical_jump_power(p, x):
    """Direct quadrature evaluation of I[x**p] at a positive x."""
    expectation = gh_expectation(lambda z: (x * np.exp(z)) ** p)
    return LAMBDA * (expectation - x**p - x * (moment(1.0) - 1.0) * p * x ** (p - 1.0))


def residual_exact(t, x):
    """PIDE residual for u=x, evaluated by direct quadrature."""
    ux = 1.0
    jump = LAMBDA * gh_expectation(
        lambda z: x * np.exp(z) - x - x * (np.exp(z) - 1.0) * ux
    )
    return jump  # u_t=0, epsilon=theta=0


def main():
    # Loop 1: u=a(t)x.  Terminal a(1)=1 and PIDE gives a'=0.
    # Loop 2: u=a(t)x+b(t).  Terminal (a(1), b(1))=(1,0), PIDE gives a'=b'=0.
    # Loop 3: u=x+c(t)x^2. c(1)=0 and PIDE gives c'+kappa_2 c=0.
    kappa_2 = jump_coefficient(2.0)
    rows = [
        {
            "loop": 1,
            "family": "a(t) x",
            "reduced_equation": "a'(t)=0, a(1)=1",
            "solution": "a(t)=1",
            "free_parameters": 0,
        },
        {
            "loop": 2,
            "family": "a(t) x + b(t)",
            "reduced_equation": "a'(t)=b'(t)=0, (a(1),b(1))=(1,0)",
            "solution": "a(t)=1, b(t)=0",
            "free_parameters": 0,
        },
        {
            "loop": 3,
            "family": "x + c(t) x^2",
            "reduced_equation": f"c'(t)+{kappa_2:.12g} c(t)=0, c(1)=0",
            "solution": "c(t)=0",
            "free_parameters": 0,
        },
    ]
    pd.DataFrame(rows).to_csv(OUT / "candidate_comparison.csv", index=False)

    x_values = np.geomspace(1e-8, 1e4, 161)
    t_values = np.linspace(0.0, 1.0, 41)
    grid_rows = []
    for t in t_values:
        for x in x_values:
            grid_rows.append({"t": t, "x": x, "residual_u_equals_x": residual_exact(t, x)})
    residuals = pd.DataFrame(grid_rows)
    residuals.to_csv(OUT / "residual_grid.csv", index=False)

    power_rows = []
    for p in (1.0, 2.0, 3.0):
        analytic = jump_coefficient(p)
        numeric = numerical_jump_power(p, 1.7) / (1.7**p)
        power_rows.append(
            {
                "power_p": p,
                "analytic_I_xp_over_xp": analytic,
                "quadrature_I_xp_over_xp": numeric,
                "absolute_difference": abs(analytic - numeric),
            }
        )
    pd.DataFrame(power_rows).to_csv(OUT / "jump_moment_check.csv", index=False)

    fig, ax = plt.subplots(figsize=(7.0, 4.2), constrained_layout=True)
    max_by_x = residuals.groupby("x", as_index=False)["residual_u_equals_x"].agg(
        lambda column: np.max(np.abs(column))
    )
    ax.loglog(max_by_x["x"], np.maximum(max_by_x["residual_u_equals_x"], 1e-20), color="#1f77b4")
    ax.set_xlabel("x")
    ax.set_ylabel(r"max$_t$ |PIDE residual for $u=x$|")
    ax.set_title("Direct Gauss--Hermite check of compensated-jump cancellation")
    ax.grid(True, which="both", alpha=0.25)
    fig.savefig(OUT / "residual_diagnostic.png", dpi=180)

    print(f"kappa_2 = {kappa_2:.16e}")
    print(f"max absolute residual grid = {residuals.residual_u_equals_x.abs().max():.16e}")
    print(f"max moment formula error = {max(row['absolute_difference'] for row in power_rows):.16e}")


if __name__ == "__main__":
    main()
