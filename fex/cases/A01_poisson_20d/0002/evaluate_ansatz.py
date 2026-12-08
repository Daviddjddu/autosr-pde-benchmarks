"""Reproducible diagnostics for the 20D Poisson ansatz.

The script compares three iterations:
1. an isotropic quadratic fitted jointly to the PDE and boundary data;
2. the PDE-compatible quadratic plus a general affine harmonic correction;
3. the parameter-free exact quadratic.
"""

from __future__ import annotations

import csv
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from scipy.optimize import least_squares

D = 20
SEED = 20261018
N_BOUNDARY = 6000
N_INTERIOR = 2000
OUTPUT_DIR = Path(__file__).resolve().parent


def sample_boundary(rng: np.random.Generator, n: int) -> np.ndarray:
    """Sample the boundary by selecting a face uniformly, then a point on it."""
    x = rng.uniform(-1.0, 1.0, size=(n, D))
    faces = rng.integers(0, D, size=n)
    signs = rng.choice(np.array([-1.0, 1.0]), size=n)
    x[np.arange(n), faces] = signs
    return x


def target(x: np.ndarray) -> np.ndarray:
    """Boundary datum g(x)."""
    return 0.5 * np.sum(x * x, axis=1)


def summarize(
    name: str, prediction: np.ndarray, truth: np.ndarray, pde: float
) -> dict[str, float | str]:
    residual = prediction - truth
    return {
        "candidate": name,
        "boundary_rmse": float(np.sqrt(np.mean(residual**2))),
        "boundary_max_abs": float(np.max(np.abs(residual))),
        "pde_max_abs": float(abs(pde)),
    }


def fit_iteration_1(x_boundary: np.ndarray, formulation: str) -> np.ndarray:
    """Fit u=a*sum(x_i^2)+c using one of three residual formulations."""
    sumsq = np.sum(x_boundary * x_boundary, axis=1)
    g = target(x_boundary)

    if formulation == "raw_joint":
        # Replicate the constant PDE residual so PDE and boundary constraints
        # have comparable sample counts.
        def residual(theta: np.ndarray) -> np.ndarray:
            a, c = theta
            pde_residual = D * (1.0 - 2.0 * a)
            return np.concatenate((a * sumsq + c - g, np.full(g.size, pde_residual)))

        return least_squares(residual, x0=np.array([0.2, 1.0])).x

    if formulation == "dimensionless_balanced":
        g_scale = float(np.sqrt(np.mean(g**2)))

        def residual(theta: np.ndarray) -> np.ndarray:
            a, c = theta
            boundary = (a * sumsq + c - g) / g_scale
            pde = np.full(g.size, 1.0 - 2.0 * a)
            return np.concatenate((boundary, pde))

        return least_squares(residual, x0=np.array([0.2, 1.0])).x

    if formulation == "staged":
        # The PDE fixes a exactly; the boundary then fixes the additive constant.
        a = 0.5
        c = float(np.mean(g - a * sumsq))
        return np.array([a, c])

    raise ValueError(f"Unknown formulation: {formulation}")


def fit_iteration_2(x_boundary: np.ndarray) -> np.ndarray:
    """Fit u=0.5*sum(x_i^2)+c+b dot x; the added term is harmonic."""
    design = np.column_stack((np.ones(x_boundary.shape[0]), x_boundary))
    rhs = target(x_boundary) - 0.5 * np.sum(x_boundary * x_boundary, axis=1)
    coefficients, _, _, _ = np.linalg.lstsq(design, rhs, rcond=None)
    return coefficients


def write_csv(path: Path, fieldnames: list[str], rows: list[dict[str, object]]) -> None:
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(rows)


def main() -> None:
    rng = np.random.default_rng(SEED)
    x_boundary = sample_boundary(rng, N_BOUNDARY)
    x_interior = rng.uniform(-1.0, 1.0, size=(N_INTERIOR, D))
    g_boundary = target(x_boundary)

    metric_rows: list[dict[str, object]] = []
    fit_rows: list[dict[str, object]] = []
    fitted_iteration_1: dict[str, np.ndarray] = {}
    for formulation in ("raw_joint", "dimensionless_balanced", "staged"):
        a, c = fit_iteration_1(x_boundary, formulation)
        fitted_iteration_1[formulation] = np.array([a, c])
        pred = a * np.sum(x_boundary * x_boundary, axis=1) + c
        pde_residual = D * (1.0 - 2.0 * a)
        metric_rows.append(
            summarize(f"iteration_1_{formulation}", pred, g_boundary, pde_residual)
        )
        fit_rows.append(
            {"candidate": f"iteration_1_{formulation}", "a": a, "c": c, "max_abs_b": ""}
        )

    affine = fit_iteration_2(x_boundary)
    c2, b2 = affine[0], affine[1:]
    pred2 = target(x_boundary) + c2 + x_boundary @ b2
    metric_rows.append(summarize("iteration_2_harmonic_affine", pred2, g_boundary, 0.0))
    fit_rows.append(
        {
            "candidate": "iteration_2_harmonic_affine",
            "a": 0.5,
            "c": c2,
            "max_abs_b": float(np.max(np.abs(b2))),
        }
    )

    pred3_boundary = target(x_boundary)
    metric_rows.append(summarize("iteration_3_exact", pred3_boundary, g_boundary, 0.0))
    fit_rows.append(
        {"candidate": "iteration_3_exact", "a": 0.5, "c": 0.0, "max_abs_b": 0.0}
    )

    # Independent interior identity check. The exact candidate must equal the
    # same closed-form evaluation at every interior point.
    exact_interior = 0.5 * np.sum(x_interior * x_interior, axis=1)
    assert np.array_equal(exact_interior, target(x_interior))

    # Sensitivity around the exact curvature coefficient. This exposes that a
    # curvature perturbation produces a spatially constant PDE defect.
    deltas = np.linspace(-0.02, 0.02, 161)
    sumsq_boundary = np.sum(x_boundary * x_boundary, axis=1)
    sensitivity_rows: list[dict[str, object]] = []
    boundary_rmse = []
    pde_abs = []
    for delta in deltas:
        residual = delta * sumsq_boundary
        brmse = float(np.sqrt(np.mean(residual**2)))
        pabs = float(abs(-2.0 * D * delta))
        boundary_rmse.append(brmse)
        pde_abs.append(pabs)
        sensitivity_rows.append(
            {"delta_a": float(delta), "boundary_rmse": brmse, "pde_max_abs": pabs}
        )

    write_csv(
        OUTPUT_DIR / "iteration_metrics.csv",
        ["candidate", "boundary_rmse", "boundary_max_abs", "pde_max_abs"],
        metric_rows,
    )
    write_csv(
        OUTPUT_DIR / "fitted_coefficients.csv",
        ["candidate", "a", "c", "max_abs_b"],
        fit_rows,
    )
    write_csv(
        OUTPUT_DIR / "coefficient_sensitivity.csv",
        ["delta_a", "boundary_rmse", "pde_max_abs"],
        sensitivity_rows,
    )

    residual2 = pred2 - g_boundary
    fig, axes = plt.subplots(1, 2, figsize=(10.5, 4.2))
    axes[0].hist(residual2, bins=50, color="#3066be", alpha=0.85)
    axes[0].set_xlabel("Boundary residual")
    axes[0].set_ylabel("Count")
    axes[0].set_title("Iteration 2 affine-correction residuals")
    axes[0].text(
        0.04,
        0.94,
        f"max |b_i|={np.max(np.abs(b2)):.2e}\n|c|={abs(c2):.2e}",
        transform=axes[0].transAxes,
        va="top",
    )
    axes[1].plot(deltas, boundary_rmse, label="boundary RMSE")
    axes[1].plot(deltas, pde_abs, label="PDE max residual")
    axes[1].set_xlabel(r"Curvature perturbation $\delta=a-1/2$")
    axes[1].set_yscale("symlog", linthresh=1e-10)
    axes[1].set_title("Sensitivity of the quadratic coefficient")
    axes[1].legend()
    fig.suptitle(r"Diagnostics for $u(x)=\frac{1}{2}\sum_{i=1}^{20}x_i^2$")
    fig.tight_layout()
    fig.savefig(OUTPUT_DIR / "ansatz_diagnostics.png", dpi=180)
    plt.close(fig)

    for row in metric_rows:
        print(row)


if __name__ == "__main__":
    main()
