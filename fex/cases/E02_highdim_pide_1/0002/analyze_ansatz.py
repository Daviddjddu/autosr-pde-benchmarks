"""Reproducible checks for the 100D additive-jump PIDE ansatz.

The calculation uses the exact Gaussian expectation for quadratic functions and
an independent seeded Monte-Carlo diagnostic for that expectation.
"""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd


@dataclass(frozen=True)
class Problem:
    d: int = 100
    theta: float = 0.3
    lam: float = 0.3
    m: float = 1.0
    s: float = 0.01
    T: float = 1.0

    @property
    def forcing(self) -> float:
        return self.lam * (self.m**2 + self.s**2) + self.theta**2


P = Problem()
OUT = Path(__file__).resolve().parent


def residual(tau: np.ndarray, q: np.ndarray, coeffs: np.ndarray) -> np.ndarray:
    """PIDE residual for u=q+(1-t)(c0+c1(1-t)+cr*q), q=||x||^2/d."""
    c0, c1, cr = coeffs
    return -c0 - 2.0 * c1 * tau + cr * (tau * P.forcing - q)


def design_matrix(tau: np.ndarray, q: np.ndarray, columns: int) -> np.ndarray:
    """Return residual design matrix for the first 1, 2, or 3 corrections."""
    all_columns = np.column_stack(
        [-np.ones_like(tau), -2.0 * tau, tau * P.forcing - q]
    )
    return all_columns[:, :columns]


def fit_iteration(name: str, columns: int, tau: np.ndarray, q: np.ndarray) -> dict[str, float | str]:
    matrix = design_matrix(tau, q, columns)
    fitted, _, _, _ = np.linalg.lstsq(matrix, np.zeros_like(tau), rcond=None)
    values = residual(tau, q, np.pad(fitted, (0, 3 - columns)))
    singular_values = np.linalg.svd(matrix, compute_uv=False)
    record: dict[str, float | str] = {
        "iteration": name,
        "corrections_fitted": columns,
        "c0": fitted[0],
        "c1": fitted[1] if columns >= 2 else 0.0,
        "cr": fitted[2] if columns >= 3 else 0.0,
        "max_abs_residual": float(np.max(np.abs(values))),
        "rms_residual": float(np.sqrt(np.mean(values**2))),
        "condition_number": float(singular_values[0] / singular_values[-1]),
    }
    return record


def monte_carlo_jump_check(seed: int = 20261018, samples: int = 50_000) -> dict[str, float]:
    """Estimate E[||Z||^2/d] independently of the analytic formula."""
    rng = np.random.default_rng(seed)
    z = rng.normal(P.m, P.s, size=(samples, P.d))
    integrand = np.mean(z**2, axis=1)
    estimate = float(np.mean(integrand))
    standard_error = float(np.std(integrand, ddof=1) / np.sqrt(samples))
    exact = P.m**2 + P.s**2
    return {
        "samples": samples,
        "estimate_E_normZ2_over_d": estimate,
        "analytic_E_normZ2_over_d": exact,
        "absolute_error": abs(estimate - exact),
        "standard_error": standard_error,
        "z_score": abs(estimate - exact) / standard_error,
    }


def main() -> None:
    # Radial states q=||x||^2/d spanning origin through large radii and all times.
    tau_grid, q_grid = np.meshgrid(
        np.linspace(0.0, 1.0, 21), np.array([0.0, 0.25, 1.0, 4.0, 9.0]), indexing="ij"
    )
    tau = tau_grid.ravel()
    q = q_grid.ravel()

    results = [
        fit_iteration("1: constant time correction", 1, tau, q),
        fit_iteration("2: quadratic time correction", 2, tau, q),
        fit_iteration("3: add radial correction", 3, tau, q),
    ]
    pd.DataFrame(results).to_csv(OUT / "candidate_results.csv", index=False)
    pd.DataFrame([monte_carlo_jump_check()]).to_csv(OUT / "monte_carlo_check.csv", index=False)

    # Deterministic residual profiles show why all three correction coefficients vanish.
    fig, axes = plt.subplots(1, 2, figsize=(10, 4), constrained_layout=True)
    bad_time = np.array([0.05, 0.0, 0.0])
    for q_value in (0.0, 1.0, 9.0):
        axes[0].plot(tau_grid[:, 0], residual(tau_grid[:, 0], np.full(21, q_value), bad_time), label=f"q={q_value:g}")
    axes[0].axhline(0.0, color="black", linewidth=0.8)
    axes[0].set(title="A nonzero time correction fails", xlabel=r"$\tau=1-t$", ylabel="PIDE residual")
    axes[0].legend()

    bad_radial = np.array([0.0, 0.0, 0.05])
    for tau_value in (0.0, 0.5, 1.0):
        axes[1].plot(q_grid[0], residual(np.full(5, tau_value), q_grid[0], bad_radial), marker="o", label=f"tau={tau_value:g}")
    axes[1].axhline(0.0, color="black", linewidth=0.8)
    axes[1].set(title="A radial correction fails", xlabel=r"$q=||x||^2/d$", ylabel="PIDE residual")
    axes[1].legend()
    fig.savefig(OUT / "residual_profiles.png", dpi=180)

    # Sensitivity: perturb each coefficient and measure the resulting residual RMS.
    rows = []
    for index, name in enumerate(("c0", "c1", "cr")):
        for delta in (-1e-4, 1e-4):
            coeffs = np.zeros(3)
            coeffs[index] = delta
            values = residual(tau, q, coeffs)
            rows.append({"coefficient": name, "perturbation": delta, "rms_residual": np.sqrt(np.mean(values**2))})
    pd.DataFrame(rows).to_csv(OUT / "sensitivity.csv", index=False)


if __name__ == "__main__":
    main()
