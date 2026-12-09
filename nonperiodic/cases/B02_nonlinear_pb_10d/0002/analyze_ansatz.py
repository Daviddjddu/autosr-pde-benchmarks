"""Fit and stress-test radial ansatzes for the 10D Poisson--Boltzmann PDE.

The script intentionally evaluates three successive model classes and several
equivalent residual formulations.  All reported dense-grid metrics use the
original (untransformed) PDE residual.
"""

from __future__ import annotations

import json
from collections.abc import Callable
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.optimize import least_squares

DIMENSION = 10
OUTDIR = Path(__file__).resolve().parent
RHO_FIT = np.linspace(0.0, 1.0, 401)
RHO_DENSE = np.linspace(0.0, 1.0, 5001)


def forcing(rho: np.ndarray) -> np.ndarray:
    """Right-hand side f as a function of rho = ||x||^2."""
    return -40.0 + np.sinh(2.0 * rho)


def pde_residual(
    rho: np.ndarray,
    value: np.ndarray,
    first: np.ndarray,
    second: np.ndarray,
) -> np.ndarray:
    """Return -Delta u + sinh(u) - f for u(x)=P(||x||^2)."""
    laplacian = 4.0 * rho * second + 2.0 * DIMENSION * first
    return -laplacian + np.sinh(value) - forcing(rho)


def transformed_residual(
    rho: np.ndarray,
    value: np.ndarray,
    first: np.ndarray,
    second: np.ndarray,
) -> np.ndarray:
    """Equivalent pointwise residual asinh(Delta u + f) - u."""
    laplacian = 4.0 * rho * second + 2.0 * DIMENSION * first
    return np.arcsinh(laplacian + forcing(rho)) - value


def constant_model(rho: np.ndarray, _: np.ndarray) -> tuple[np.ndarray, ...]:
    """Iteration 1: boundary-only baseline u=2."""
    return 2.0 + 0.0 * rho, 0.0 * rho, 0.0 * rho


def affine_model(rho: np.ndarray, theta: np.ndarray) -> tuple[np.ndarray, ...]:
    """Iteration 2: u=a+(2-a)rho, with boundary value built in."""
    (a,) = theta
    value = a + (2.0 - a) * rho
    first = (2.0 - a) + 0.0 * rho
    second = 0.0 * rho
    return value, first, second


def rich_model(rho: np.ndarray, theta: np.ndarray) -> tuple[np.ndarray, ...]:
    """Iteration 3: u=2rho+(1-rho)(c0+c1 rho+c2 rho^2)."""
    c0, c1, c2 = theta
    value = 2.0 * rho + (1.0 - rho) * (c0 + c1 * rho + c2 * rho**2)
    first = 2.0 + (c1 - c0) + 2.0 * (c2 - c1) * rho - 3.0 * c2 * rho**2
    second = 2.0 * (c2 - c1) - 6.0 * c2 * rho
    return value, first, second


Model = Callable[[np.ndarray, np.ndarray], tuple[np.ndarray, ...]]


def fit_model(
    model: Model,
    initial: np.ndarray,
    formulation: str,
) -> tuple[np.ndarray, float, int]:
    """Fit one model under one residual formulation."""

    def objective(theta: np.ndarray) -> np.ndarray:
        value, first, second = model(RHO_FIT, theta)
        if formulation.startswith("direct"):
            residual = pde_residual(RHO_FIT, value, first, second)
        else:
            residual = transformed_residual(RHO_FIT, value, first, second)
        if formulation.endswith("volume"):
            # Uniform volume in a 10-ball gives rho density (d/2)rho^(d/2-1).
            residual = residual * np.sqrt(5.0 * RHO_FIT**4)
        return residual

    loss = "soft_l1" if formulation == "direct_robust" else "linear"
    result = least_squares(
        objective,
        initial,
        loss=loss,
        f_scale=1.0,
        xtol=1e-14,
        ftol=1e-14,
        gtol=1e-14,
        max_nfev=5000,
    )
    return result.x, float(np.linalg.norm(result.fun)), result.nfev


def metrics(model: Model, theta: np.ndarray) -> dict[str, float]:
    """Compute original-PDE residual and constraint diagnostics."""
    value, first, second = model(RHO_DENSE, theta)
    residual = pde_residual(RHO_DENSE, value, first, second)
    uniform_rmse = float(np.sqrt(np.trapezoid(residual**2, RHO_DENSE)))
    volume_rmse = float(
        np.sqrt(np.trapezoid(5.0 * RHO_DENSE**4 * residual**2, RHO_DENSE))
    )
    return {
        "uniform_rmse": uniform_rmse,
        "volume_rmse": volume_rmse,
        "max_abs_residual": float(np.max(np.abs(residual))),
        "boundary_error": float(abs(value[-1] - 2.0)),
        "min_u": float(np.min(value)),
        "max_u": float(np.max(value)),
    }


def run_fits() -> pd.DataFrame:
    """Run all three iterations and return a tidy results table."""
    rows: list[dict[str, float | int | str]] = []
    base_metrics = metrics(constant_model, np.empty(0))
    rows.append(
        {
            "iteration": 1,
            "model": "constant u=2",
            "formulation": "not fitted",
            "start": "n/a",
            "parameters": "[]",
            "objective_norm": np.nan,
            "nfev": 0,
            **base_metrics,
        }
    )

    formulations = ["direct_uniform", "direct_volume", "direct_robust", "asinh_uniform"]
    for formulation in formulations:
        theta, norm, nfev = fit_model(affine_model, np.array([1.0]), formulation)
        rows.append(
            {
                "iteration": 2,
                "model": "a+(2-a)rho",
                "formulation": formulation,
                "start": "[1.0]",
                "parameters": json.dumps(theta.tolist()),
                "objective_norm": norm,
                "nfev": nfev,
                **metrics(affine_model, theta),
            }
        )

    starts = [
        np.array([0.5, -0.5, 0.25]),
        np.array([-1.0, 1.5, -0.75]),
        np.array([2.0, -2.0, 1.0]),
    ]
    for formulation in formulations:
        for initial in starts:
            theta, norm, nfev = fit_model(rich_model, initial, formulation)
            rows.append(
                {
                    "iteration": 3,
                    "model": "2rho+(1-rho)(c0+c1rho+c2rho^2)",
                    "formulation": formulation,
                    "start": json.dumps(initial.tolist()),
                    "parameters": json.dumps(theta.tolist()),
                    "objective_norm": norm,
                    "nfev": nfev,
                    **metrics(rich_model, theta),
                }
            )
    return pd.DataFrame(rows)


def make_plots(results: pd.DataFrame) -> None:
    """Save residual and coefficient-stability diagnostics."""
    fig, ax = plt.subplots(figsize=(7.2, 4.6))
    for label, model, theta in [
        ("Iteration 1: u=2", constant_model, np.empty(0)),
        ("Iteration 2/final: u=2rho", affine_model, np.array([0.0])),
    ]:
        value, first, second = model(RHO_DENSE, theta)
        residual = pde_residual(RHO_DENSE, value, first, second)
        ax.plot(RHO_DENSE, residual, label=label, linewidth=2)
    ax.axhline(0.0, color="black", linewidth=0.8)
    ax.set_xlabel(r"$\rho=\|x\|^2$")
    ax.set_ylabel(r"PDE residual $-\Delta u+\sinh(u)-f$")
    ax.set_title("Residual profile of baseline and final ansatz")
    ax.legend()
    fig.tight_layout()
    fig.savefig(OUTDIR / "residual_profiles.png", dpi=180)
    plt.close(fig)

    rich = results[results["iteration"] == 3].copy()
    coefficients = np.array([json.loads(item) for item in rich["parameters"]])
    fig, ax = plt.subplots(figsize=(7.2, 4.6))
    x = np.arange(len(rich))
    for index, name in enumerate(["c0", "c1", "c2"]):
        ax.plot(x, np.abs(coefficients[:, index]), "o-", label=name)
    ax.set_yscale("symlog", linthresh=1e-15)
    ax.set_xlabel("fit (four formulations x three initializations)")
    ax.set_ylabel("absolute fitted correction coefficient")
    ax.set_title("Richer-family correction collapses to zero")
    ax.legend()
    fig.tight_layout()
    fig.savefig(OUTDIR / "coefficient_stability.png", dpi=180)
    plt.close(fig)


def self_check(results: pd.DataFrame) -> None:
    """Check calculus, boundary construction, and numerical recovery."""
    value, first, second = affine_model(RHO_DENSE, np.array([0.0]))
    assert np.max(np.abs(value - 2.0 * RHO_DENSE)) == 0.0
    assert np.max(np.abs(first - 2.0)) == 0.0
    assert np.max(np.abs(second)) == 0.0
    exact = pde_residual(RHO_DENSE, value, first, second)
    assert np.max(np.abs(exact)) < 2e-14
    assert value[-1] == 2.0
    affine = results[results["iteration"] == 2]
    affine_worst = float(affine["max_abs_residual"].max())
    assert affine_worst < 1e-10, f"affine fit residual too large: {affine_worst}"
    rich = results[results["iteration"] == 3]
    rich_worst = float(rich["max_abs_residual"].max())
    # The soft-L1 run terminates around 1e-8 because its gradient flattens near
    # zero; the ordinary and transformed least-squares fits reach roundoff.
    assert rich_worst < 2e-8, f"rich fit residual too large: {rich_worst}"


def main() -> None:
    results = run_fits()
    print(results.to_string(index=False))
    self_check(results)
    results.to_csv(OUTDIR / "fit_results.csv", index=False)
    make_plots(results)

    rich_parameters = np.array(
        [
            json.loads(item)
            for item in results.loc[results["iteration"] == 3, "parameters"]
        ]
    )
    summary = {
        "constant_baseline": metrics(constant_model, np.empty(0)),
        "exact_candidate": metrics(affine_model, np.array([0.0])),
        "rich_max_abs_coefficient": float(np.max(np.abs(rich_parameters))),
        "rich_median_abs_coefficient": float(np.median(np.abs(rich_parameters))),
        "number_of_rich_fits": len(rich_parameters),
    }
    (OUTDIR / "summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
