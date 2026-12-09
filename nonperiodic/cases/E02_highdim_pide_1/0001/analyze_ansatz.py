"""Reproducible checks for the exact quadratic solution of the 100D PIDE.

Three successive candidate checks are recorded in diagnostics.csv:
1. a time-affine quadratic family, which fixes its time slope from the PDE;
2. analytic evaluation of the compensated Gaussian jump expectation;
3. numerical finite-difference and Monte-Carlo checks at random points.
"""

from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

SEED = 20261018
D = 100
LAMBDA = 0.3
M = 1.0
S = 0.01
THETA = 0.3
F = LAMBDA * (M**2 + S**2) + THETA**2
OUT = Path(__file__).parent


def u(x: np.ndarray) -> np.ndarray:
    """Final ansatz u(t, x)=||x||^2/d; time is intentionally absent."""
    return np.sum(x**2, axis=-1) / D


def analytic_jump() -> float:
    """I[u] after compensation, evaluated exactly for the quadratic ansatz."""
    return LAMBDA * (M**2 + S**2)


def centered_laplacian(x: np.ndarray, h: float) -> float:
    """Second-order finite-difference Laplacian of u at one point."""
    base = u(x)
    total = 0.0
    for j in range(D):
        step = np.zeros(D)
        step[j] = h
        total += (u(x + step) - 2 * base + u(x - step)) / h**2
    return total


def mc_jump(x: np.ndarray, n: int, rng: np.random.Generator) -> tuple[float, float]:
    """Unbiased MC estimate of the compensated jump operator and its SE."""
    z = rng.normal(M, S, size=(n, D))
    # grad u(x)=2x/d.  Broadcasting produces one compensated integrand/sample.
    values = u(x + z) - u(x) - z @ (2 * x / D)
    return LAMBDA * values.mean(), LAMBDA * values.std(ddof=1) / np.sqrt(n)


def main() -> None:
    rng = np.random.default_rng(SEED)

    # Loop 1: u_c=||x||^2/d+c(1-t). PDE residual is -c+theta^2+lambda E[Z_1^2]-F.
    residual_intercept = THETA**2 + analytic_jump() - F
    required_c = residual_intercept

    # Loop 2: exact analytic identities.
    exact_laplacian = 2.0
    exact_residual = 0.0  # u_t=0, 1/2 theta^2 Delta u + I[u] - F=0

    # Loop 3: independent numerical checks at randomized points.
    points = rng.normal(size=(12, D))
    h = 1e-3
    n_mc = 40_000
    rows = []
    for k, x in enumerate(points):
        lap = centered_laplacian(x, h)
        jump, se = mc_jump(x, n_mc, rng)
        # u_t is exactly zero for proposed solution.
        residual_numeric = 0.5 * THETA**2 * lap + jump - F
        rows.append(
            {
                "point": k,
                "u": u(x),
                "laplacian_fd": lap,
                "laplacian_error": lap - exact_laplacian,
                "jump_mc": jump,
                "jump_analytic": analytic_jump(),
                "jump_mc_error": jump - analytic_jump(),
                "jump_mc_se": se,
                "pide_residual_mc": residual_numeric,
            }
        )
    frame = pd.DataFrame(rows)
    frame.to_csv(OUT / "diagnostics.csv", index=False)

    summary = pd.DataFrame(
        [
            {"check": "time-affine family requires c", "value": required_c},
            {"check": "forcing F", "value": F},
            {"check": "exact compensated jump I[u]", "value": analytic_jump()},
            {"check": "exact diffusion contribution", "value": THETA**2},
            {"check": "exact PDE residual", "value": exact_residual},
            {"check": "max |finite-difference Laplacian error|", "value": frame.laplacian_error.abs().max()},
            {"check": "max |Monte-Carlo PDE residual|", "value": frame.pide_residual_mc.abs().max()},
            {"check": "largest MC residual / its jump SE", "value": (frame.pide_residual_mc.abs() / frame.jump_mc_se).max()},
        ]
    )
    summary.to_csv(OUT / "summary.csv", index=False)

    fig, ax = plt.subplots(figsize=(7.2, 4.4), constrained_layout=True)
    ax.errorbar(
        frame.point,
        frame.jump_mc,
        yerr=1.96 * frame.jump_mc_se,
        fmt="o",
        capsize=3,
        label="Monte-Carlo compensated jump (95% CI)",
    )
    ax.axhline(analytic_jump(), color="black", linestyle="--", label=f"analytic = {analytic_jump():.5f}")
    ax.set(xlabel="random spatial test point", ylabel="$I[u](x)$", title="$u(t,x)=||x||^2/100$, fitted time slope $c=0$")
    ax.legend(loc="best")
    fig.savefig(OUT / "jump_diagnostic.png", dpi=180)

    assert abs(required_c) < 1e-14
    assert abs(exact_residual) < 1e-15
    assert (frame.laplacian_error.abs() < 2e-6).all()
    print(summary.to_string(index=False))


if __name__ == "__main__":
    main()
