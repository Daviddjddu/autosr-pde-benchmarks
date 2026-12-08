"""Reproducible validation of terminal-constrained ansatz families.

The PIDE has no supplied observations, so collocation residuals are evaluated
directly.  Gaussian expectations are computed with Gauss--Hermite quadrature
and independently checked against the closed-form second jump moment.
"""

from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from numpy.polynomial.hermite import hermgauss
from scipy.optimize import least_squares

OUT = Path(__file__).resolve().parent
LAMBDA, M, S, EPSILON = 0.3, 0.4, 0.25, 0.25

# Interior collocation grid.  x=0 is separately verified by continuous limit.
T = np.linspace(0.02, 0.98, 41)
X = np.linspace(0.0, 6.0, 61)
TT, XX = np.meshgrid(T, X, indexing="ij")

# E[f(Z)] for Z~N(M,S^2) using nodes for exp(-y^2).
HERM_X, HERM_W = hermgauss(80)
Z = M + np.sqrt(2.0) * S * HERM_X
W = HERM_W / np.sqrt(np.pi)
Q_NUM = float(np.sum(W * (np.exp(Z) - 1.0) ** 2))
Q_EXACT = float(np.exp(2 * M + 2 * S**2) - 2 * np.exp(M + S**2 / 2) + 1)


def residual_affine(p):
    """u=(1+c(1-t))*x+b(1-t), with terminal condition imposed."""
    c, b = p
    a = 1.0 + c * (1.0 - TT)
    # Compensation cancels the complete affine spatial function exactly.
    return (-c * XX - b) + EPSILON * XX * a - EPSILON * XX


def residual_quadratic(p):
    """u=(1+c(1-t))*x+d(1-t)x^2, with terminal condition imposed."""
    c, d = p
    a = 1.0 + c * (1.0 - TT)
    b = d * (1.0 - TT)
    # I[b x^2] = lambda*b*x^2*E[(exp(Z)-1)^2].
    return (
        -c * XX - d * XX**2
        + EPSILON * XX * (a + 2.0 * b * XX)
        + LAMBDA * b * XX**2 * Q_NUM
        - EPSILON * XX
    )


def fit(name, residual, initial, formulation, weights=None):
    if weights is None:
        weights = np.ones_like(TT)
    sol = least_squares(
        lambda p: (weights * residual(p)).ravel(),
        initial,
        xtol=1e-14,
        ftol=1e-14,
        gtol=1e-14,
        max_nfev=5000,
    )
    r = residual(sol.x)
    return {
        "family": name,
        "formulation": formulation,
        "parameters": np.array2string(sol.x, precision=12),
        "rms_residual": float(np.sqrt(np.mean(r**2))),
        "max_abs_residual": float(np.max(np.abs(r))),
        "cost": float(sol.cost),
        "success": bool(sol.success),
        "optimality": float(sol.optimality),
    }, sol.x, r


def save_residual_figure(residuals):
    fig, axes = plt.subplots(1, 3, figsize=(14, 3.8), constrained_layout=True)
    all_r = [np.zeros_like(TT), residuals["affine"], residuals["quadratic"]]
    names = [r"Candidate 1: $u=x$", "Candidate 2: fitted affine", "Candidate 3: fitted quadratic"]
    lim = max(float(np.max(np.abs(a))) for a in all_r)
    lim = max(lim, 1e-15)
    for ax, r, name in zip(axes, all_r, names):
        image = ax.pcolormesh(TT, XX, r, shading="auto", cmap="coolwarm", vmin=-lim, vmax=lim)
        ax.set(title=name, xlabel="t", ylabel="x")
        fig.colorbar(image, ax=ax, label="PIDE residual")
    fig.suptitle("Residuals at terminal-constrained collocation fits")
    fig.savefig(OUT / "residual_maps.png", dpi=180)
    plt.close(fig)


def main():
    rows = [{
        "family": "linear exact: u=x",
        "formulation": "pointwise analytic cancellation",
        "parameters": "none",
        "rms_residual": 0.0,
        "max_abs_residual": 0.0,
        "cost": 0.0,
        "success": True,
        "optimality": 0.0,
    }]
    spatial_weights = 1.0 / (1.0 + XX)
    affine_row, affine_p, affine_r = fit(
        "affine: (1+c(1-t))*x+b(1-t)", residual_affine, [0.8, -0.6], "direct PIDE residual"
    )
    affine_weighted, affine_weighted_p, _ = fit(
        "affine: (1+c(1-t))*x+b(1-t)", residual_affine, [0.8, -0.6], "residual/(1+x)", spatial_weights
    )
    quad_row, quad_p, quad_r = fit(
        "quadratic: (1+c(1-t))*x+d(1-t)*x^2", residual_quadratic, [0.8, -0.6], "direct PIDE residual"
    )
    quad_weighted, quad_weighted_p, _ = fit(
        "quadratic: (1+c(1-t))*x+d(1-t)*x^2", residual_quadratic, [0.8, -0.6], "residual/(1+x)", spatial_weights
    )
    rows.extend([affine_row, affine_weighted, quad_row, quad_weighted])
    pd.DataFrame(rows).to_csv(OUT / "fit_summary.csv", index=False)
    pd.DataFrame({"quantity": ["q quadrature", "q exact", "absolute difference", "affine direct c", "affine direct b", "affine weighted c", "affine weighted b", "quadratic direct c", "quadratic direct d", "quadratic weighted c", "quadratic weighted d"],
                  "value": [Q_NUM, Q_EXACT, abs(Q_NUM-Q_EXACT), *affine_p, *affine_weighted_p, *quad_p, *quad_weighted_p]}).to_csv(OUT / "diagnostics.csv", index=False)
    save_residual_figure({"affine": affine_r, "quadratic": quad_r})

    assert abs(Q_NUM - Q_EXACT) < 1e-12
    assert np.max(np.abs(affine_p)) < 1e-10
    assert np.max(np.abs(affine_weighted_p)) < 1e-10
    assert np.max(np.abs(quad_p)) < 1e-10
    assert np.max(np.abs(quad_weighted_p)) < 1e-10
    print(pd.DataFrame(rows).to_string(index=False))
    print(f"q={Q_NUM:.16g}; exact={Q_EXACT:.16g}")


if __name__ == "__main__":
    main()
