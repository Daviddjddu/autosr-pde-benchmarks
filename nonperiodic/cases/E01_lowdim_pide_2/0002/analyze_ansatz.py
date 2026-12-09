"""Reproducible checks for the compensated multiplicative-jump PIDE ansatz.

Three terminal-constrained families are fit on a deterministic collocation grid:
linear, affine, and a quadratic perturbation of the exact linear solution.
"""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd


@dataclass(frozen=True)
class Problem:
    """Fixed parameters of the PIDE."""

    epsilon: float = 0.25
    jump_rate: float = 0.3
    jump_mean: float = 0.4
    jump_std: float = 0.25


P = Problem()
OUT = Path(__file__).parent


def normal_exp_moment(power: float, problem: Problem = P) -> float:
    """Return E[exp(power Z)] for Z ~ N(m, s^2)."""
    return float(np.exp(power * problem.jump_mean + 0.5 * power**2 * problem.jump_std**2))


def jump_eigenvalue(power: float, problem: Problem = P) -> float:
    """Coefficient C_p in I[x^p] = C_p x^p."""
    return problem.jump_rate * (
        normal_exp_moment(power, problem)
        - 1.0
        - power * (normal_exp_moment(1.0, problem) - 1.0)
    )


def quadrature_jump_for_monomial(power: float, x: np.ndarray, problem: Problem = P) -> np.ndarray:
    """Evaluate I[x^p] by deterministic Gauss-Hermite quadrature."""
    nodes, weights = np.polynomial.hermite.hermgauss(80)
    z = problem.jump_mean + np.sqrt(2.0) * problem.jump_std * nodes
    # For x>0, f(x exp(z))-f(x)-x(exp(z)-1) f'(x), f=x^power.
    terms = x[:, None] ** power * (
        np.exp(power * z)[None, :]
        - 1.0
        - power * (np.exp(z)[None, :] - 1.0)
    )
    return problem.jump_rate * terms.dot(weights / np.sqrt(np.pi))


def least_squares_scalar(feature: np.ndarray, weights: np.ndarray) -> tuple[float, float]:
    """Fit the zero target by weighted least squares and return (coefficient, RMSE)."""
    coefficient = float(np.sum(weights * feature * 0.0) / np.sum(weights * feature**2))
    residual = coefficient * feature
    rmse = float(np.sqrt(np.mean(residual**2)))
    return coefficient, rmse


def build_grid() -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Return flattened (t, x, normalized weights) collocation arrays."""
    t_1d = np.linspace(0.0, 0.95, 20)
    x_1d = np.geomspace(1.0e-3, 20.0, 160)
    t, x = np.meshgrid(t_1d, x_1d, indexing="ij")
    # Equal log-x/time weighting prevents large x from dominating a direct residual fit.
    weights = np.full(t.size, 1.0 / t.size)
    return t.ravel(), x.ravel(), weights


def fit_candidates() -> tuple[pd.DataFrame, pd.DataFrame]:
    """Fit three nested terminal-constrained candidate families."""
    t, x, weights = build_grid()
    c2 = jump_eigenvalue(2.0)
    features = {
        "linear: u=[1+a(1-t)]x": x * (-1.0 + P.epsilon * (1.0 - t)),
        "affine: u=[1+a(1-t)]x+b(1-t) [a]": x * (-1.0 + P.epsilon * (1.0 - t)),
        "affine: u=[1+a(1-t)]x+b(1-t) [b]": -np.ones_like(x),
        "quadratic: u=x+c(1-t)x^2": x**2
        * (-1.0 + (1.0 - t) * (2.0 * P.epsilon + c2)),
    }
    rows: list[dict[str, float | str]] = []
    for name, feature in features.items():
        direct, direct_rmse = least_squares_scalar(feature, np.ones_like(weights))
        normalized, normalized_rmse = least_squares_scalar(feature, weights)
        rows.append(
            {
                "candidate_parameter": name,
                "direct_residual_fit": direct,
                "direct_rmse": direct_rmse,
                "log_x_balanced_fit": normalized,
                "log_x_balanced_rmse": normalized_rmse,
            }
        )

    # Direct quadrature residual of the selected u=x, at all collocation points.
    numerical_jump = quadrature_jump_for_monomial(1.0, x)
    residual = P.epsilon * x - P.epsilon * x + numerical_jump
    grid = pd.DataFrame({"t": t, "x": x, "quadrature_jump": numerical_jump, "residual": residual})
    return pd.DataFrame(rows), grid


def write_outputs(metrics: pd.DataFrame, grid: pd.DataFrame) -> None:
    """Save diagnostics and a residual plot for the selected exact ansatz."""
    metrics.to_csv(OUT / "candidate_fit_metrics.csv", index=False)
    grid.to_csv(OUT / "residual_grid.csv", index=False)
    summary = pd.DataFrame(
        [
            {
                "quantity": "E[exp(Z)]",
                "value": normal_exp_moment(1.0),
            },
            {
                "quantity": "C_1, analytical jump eigenvalue",
                "value": jump_eigenvalue(1.0),
            },
            {
                "quantity": "C_2, quadratic jump eigenvalue",
                "value": jump_eigenvalue(2.0),
            },
            {
                "quantity": "max abs quadrature residual for u=x",
                "value": float(grid["residual"].abs().max()),
            },
        ]
    )
    summary.to_csv(OUT / "jump_diagnostics.csv", index=False)

    fig, ax = plt.subplots(figsize=(7.2, 4.6))
    for time in (0.0, 0.5, 0.95):
        selection = grid[np.isclose(grid["t"], time)]
        ax.semilogx(selection["x"], np.abs(selection["residual"]), label=f"t={time:g}")
    ax.set_xlabel("x")
    ax.set_ylabel(r"absolute numerical PIDE residual")
    ax.set_title(r"Selected ansatz $u(t,x)=x$ (no fitted parameters)")
    ax.legend()
    ax.grid(True, which="both", alpha=0.25)
    fig.tight_layout()
    fig.savefig(OUT / "exact_ansatz_residual.png", dpi=180)
    plt.close(fig)


def main() -> None:
    metrics, grid = fit_candidates()
    write_outputs(metrics, grid)
    print(metrics.to_string(index=False))
    print(f"max |quadrature residual| = {grid['residual'].abs().max():.3e}")


if __name__ == "__main__":
    main()
