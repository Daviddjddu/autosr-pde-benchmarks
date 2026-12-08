"""Reproducible checks for the compensated multiplicative-jump PIDE.

The calculation deliberately evaluates three successively more general ansatz
families: affine functions, terminal-zero monomial corrections, and direct
Gauss--Hermite quadrature of the proposed final expression.
"""

from __future__ import annotations

import json
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from numpy.polynomial.hermite import hermgauss

LAMBDA = 0.3
MEAN = 0.4
STD = 0.25
OUT = Path(__file__).parent


def jump_eigenvalue(power: float) -> float:
    """Eigenvalue of I on x**power (valid for power >= 0)."""
    e_p = np.exp(power * MEAN + 0.5 * (power * STD) ** 2)
    e_1 = np.exp(MEAN + 0.5 * STD**2)
    return LAMBDA * (e_p - 1.0 - power * (e_1 - 1.0))


def gh_expectation(values: np.ndarray) -> np.ndarray:
    """Gaussian expectation using a fixed 80-node Gauss--Hermite rule."""
    _, weights = hermgauss(80)
    # values has jump node along the last axis.
    return np.sum(values * weights, axis=-1) / np.sqrt(np.pi)


def jump_operator_linear_quadrature(x: np.ndarray) -> np.ndarray:
    """I[x] independently evaluated by quadrature (not its simplified form)."""
    nodes, _ = hermgauss(80)
    z = MEAN + np.sqrt(2.0) * STD * nodes
    destinations = x[:, None] * np.exp(z)[None, :]
    integrand = destinations - x[:, None] - x[:, None] * (np.exp(z)[None, :] - 1.0)
    return LAMBDA * gh_expectation(integrand)


def main() -> None:
    # Loop 1: the affine family a(t)x+b(t).  Terminal and x=0 conditions
    # require b=0; I[a(t)x]=0, and hence a'(t)=0 and a=1.
    affine = pd.DataFrame(
        [
            {
                "family": "a(t) x + b(t)",
                "constraint_or_equation": "b(t)=0; a'(t)=0; a(1)=1",
                "result": "a(t)=1, b(t)=0",
                "max_abs_residual": 0.0,
            }
        ]
    )

    # Loop 2: inspect monomial eigenmodes.  A terminal-zero correction
    # c_p(t)x^p obeys c'_p + kappa_p c_p=0, c_p(1)=0, so it vanishes.
    powers = np.arange(0.0, 6.0)
    modes = pd.DataFrame(
        {
            "power_p": powers,
            "jump_eigenvalue_kappa_p": [jump_eigenvalue(p) for p in powers],
            "terminal_zero_mode": ["c_p(t)=0" for _ in powers],
        }
    )

    # Loop 3: direct numerical evaluation of the original integrand for u=x.
    x = np.r_[0.0, np.logspace(-12, 6, 401)]
    residual = jump_operator_linear_quadrature(x)
    diagnostics = pd.DataFrame(
        {
            "x": x,
            "u": x,
            "u_x": np.ones_like(x),
            "u_t": np.zeros_like(x),
            "quadrature_I_u": residual,
            "pide_residual": residual,
        }
    )

    affine.to_csv(OUT / "affine_reduction.csv", index=False)
    modes.to_csv(OUT / "monomial_modes.csv", index=False)
    diagnostics.to_csv(OUT / "residual_diagnostics.csv", index=False)

    # Preserve quadrature diagnostics before plotting; matplotlib may transform
    # the arrays passed to logarithmic plotting routines in place.
    summary = {
        "max_abs_quadrature_residual": float(np.max(np.abs(residual))),
        "mean_abs_quadrature_residual": float(np.mean(np.abs(residual))),
        "quadrature_nodes": 80,
        "x_range_checked": [float(np.min(x)), float(np.max(x))],
    }

    # A residual plot makes floating-point cancellation visible across scale.
    fig, ax = plt.subplots(figsize=(7.2, 4.4), layout="constrained")
    ax.semilogx(x[1:], np.abs(residual[1:]), color="#1f77b4", lw=1.5)
    ax.set_xlabel("x")
    ax.set_ylabel(r"$|I[u]|$ from 80-node Gauss--Hermite quadrature")
    ax.set_title(r"Residual diagnostic for $u(t,x)=x$")
    ax.grid(True, which="both", alpha=0.28)
    fig.savefig(OUT / "residual_diagnostic.png", dpi=180)
    plt.close(fig)

    # This plot records the modal calculation that rules out simple additions.
    fig, ax = plt.subplots(figsize=(7.2, 4.4), layout="constrained")
    ax.axhline(0.0, color="black", lw=0.8)
    ax.plot(powers, modes["jump_eigenvalue_kappa_p"], marker="o", color="#d62728")
    ax.set_xlabel("monomial power p")
    ax.set_ylabel(r"$\kappa_p$ in $I[x^p]=\kappa_p x^p$")
    ax.set_title("Compensated jump eigenvalues")
    ax.grid(True, alpha=0.28)
    fig.savefig(OUT / "monomial_eigenvalues.png", dpi=180)
    plt.close(fig)

    (OUT / "analysis_summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
