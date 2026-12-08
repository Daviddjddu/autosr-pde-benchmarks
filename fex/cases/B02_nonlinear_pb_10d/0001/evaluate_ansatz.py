"""Fit and diagnose radial ansatzes for the 10D Poisson--Boltzmann PDE."""

from __future__ import annotations

import csv
from dataclasses import dataclass
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import sympy as sp
from scipy.optimize import least_squares

DIMENSION = 10
OUTPUT_DIR = Path(__file__).resolve().parent


@dataclass(frozen=True)
class FitResult:
    model: str
    objective: str
    start: str
    coefficients: np.ndarray
    cost: float
    rms_uniform_s: float
    rms_volume: float
    max_abs_residual: float
    boundary_error: float


def polynomial_state(s: np.ndarray, coefficients: np.ndarray) -> tuple[np.ndarray, ...]:
    """Return u(s), du/ds, and d2u/ds2 for coefficients in ascending order."""
    powers = np.arange(coefficients.size)
    u = np.sum(coefficients[:, None] * s[None, :] ** powers[:, None], axis=0)
    if coefficients.size > 1:
        du = np.sum(
            (powers[1:] * coefficients[1:])[:, None]
            * s[None, :] ** (powers[1:, None] - 1),
            axis=0,
        )
    else:
        du = np.zeros_like(s)
    if coefficients.size > 2:
        d2u = np.sum(
            (powers[2:] * (powers[2:] - 1) * coefficients[2:])[:, None]
            * s[None, :] ** (powers[2:, None] - 2),
            axis=0,
        )
    else:
        d2u = np.zeros_like(s)
    return u, du, d2u


def pde_residual(s: np.ndarray, coefficients: np.ndarray) -> np.ndarray:
    """Compute -Delta u + sinh(u) - f for a radial polynomial in s=||x||^2."""
    u, du, d2u = polynomial_state(s, coefficients)
    laplacian = 4.0 * s * d2u + 2.0 * DIMENSION * du
    return -laplacian + np.sinh(u) + 40.0 - np.sinh(2.0 * s)


def constrained_coefficients(parameters: np.ndarray, degree: int) -> np.ndarray:
    """Enforce u(1)=2 by eliminating the linear coefficient."""
    if degree == 1:
        constant = parameters[0]
        return np.array([constant, 2.0 - constant])
    if degree == 2:
        constant, quadratic = parameters
        return np.array([constant, 2.0 - constant - quadratic, quadratic])
    raise ValueError(f"Unsupported degree: {degree}")


def quadrature_nodes(count: int = 160) -> tuple[np.ndarray, np.ndarray]:
    """Gauss--Legendre nodes and normalized 10D volume weights in s."""
    raw_nodes, raw_weights = np.polynomial.legendre.leggauss(count)
    s = 0.5 * (raw_nodes + 1.0)
    weights = 0.5 * raw_weights * (DIMENSION / 2.0) * s ** (DIMENSION / 2.0 - 1.0)
    return s, weights / weights.sum()


def objective_residual(
    parameters: np.ndarray,
    degree: int,
    objective: str,
    s_uniform: np.ndarray,
    s_volume: np.ndarray,
    volume_weights: np.ndarray,
) -> np.ndarray:
    coefficients = constrained_coefficients(parameters, degree)
    if objective == "uniform-s L2":
        return pde_residual(s_uniform, coefficients) / np.sqrt(s_uniform.size)
    if objective == "10D-volume L2":
        return pde_residual(s_volume, coefficients) * np.sqrt(volume_weights)
    if objective == "uniform-s soft-L1":
        # least_squares applies the soft-L1 loss to these direct residuals.
        return pde_residual(s_uniform, coefficients) / np.sqrt(s_uniform.size)
    raise ValueError(f"Unknown objective: {objective}")


def diagnostics(coefficients: np.ndarray) -> tuple[float, float, float, float]:
    dense = np.linspace(0.0, 1.0, 5001)
    residual = pde_residual(dense, coefficients)
    s_volume, volume_weights = quadrature_nodes(300)
    residual_volume = pde_residual(s_volume, coefficients)
    rms_uniform = float(np.sqrt(np.mean(residual**2)))
    rms_volume = float(np.sqrt(np.sum(volume_weights * residual_volume**2)))
    max_abs = float(np.max(np.abs(residual)))
    boundary_error = float(abs(np.sum(coefficients) - 2.0))
    return rms_uniform, rms_volume, max_abs, boundary_error


def fit_model(degree: int, objective: str, start: np.ndarray) -> FitResult:
    s_uniform = np.linspace(0.0, 1.0, 401)
    s_volume, volume_weights = quadrature_nodes()
    loss = "soft_l1" if objective == "uniform-s soft-L1" else "linear"
    result = least_squares(
        objective_residual,
        start,
        args=(degree, objective, s_uniform, s_volume, volume_weights),
        loss=loss,
        f_scale=0.1,
        xtol=1e-14,
        ftol=1e-14,
        gtol=1e-14,
        max_nfev=10000,
    )
    coefficients = constrained_coefficients(result.x, degree)
    metrics = diagnostics(coefficients)
    return FitResult(
        model="affine in s" if degree == 1 else "quadratic in s",
        objective=objective,
        start=np.array2string(start, precision=2, separator=","),
        coefficients=coefficients,
        cost=float(result.cost),
        rms_uniform_s=metrics[0],
        rms_volume=metrics[1],
        max_abs_residual=metrics[2],
        boundary_error=metrics[3],
    )


def run_fits() -> list[FitResult]:
    results: list[FitResult] = []
    objectives = ("uniform-s L2", "10D-volume L2", "uniform-s soft-L1")
    affine_starts = (np.array([-2.0]), np.array([0.7]), np.array([3.0]))
    quartic_starts = (
        np.array([-2.0, 1.0]),
        np.array([0.5, -1.0]),
        np.array([3.0, 2.0]),
    )
    for objective in objectives:
        for start in affine_starts:
            results.append(fit_model(1, objective, start))
        for start in quartic_starts:
            results.append(fit_model(2, objective, start))
    return results


def write_csv(results: list[FitResult]) -> None:
    fieldnames = [
        "model",
        "objective",
        "start",
        "coefficients_ascending_in_s",
        "cost",
        "rms_uniform_s",
        "rms_10d_volume",
        "max_abs_residual",
        "boundary_error",
    ]
    with (OUTPUT_DIR / "fit_diagnostics.csv").open(
        "w", newline="", encoding="utf-8"
    ) as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames)
        writer.writeheader()
        for item in results:
            writer.writerow(
                {
                    "model": item.model,
                    "objective": item.objective,
                    "start": item.start,
                    "coefficients_ascending_in_s": np.array2string(
                        item.coefficients, precision=16, separator=","
                    ),
                    "cost": f"{item.cost:.16e}",
                    "rms_uniform_s": f"{item.rms_uniform_s:.16e}",
                    "rms_10d_volume": f"{item.rms_volume:.16e}",
                    "max_abs_residual": f"{item.max_abs_residual:.16e}",
                    "boundary_error": f"{item.boundary_error:.16e}",
                }
            )


def make_residual_plot(results: list[FitResult]) -> None:
    dense = np.linspace(0.0, 1.0, 1001)
    baseline = np.array([2.0])
    best_affine = min(
        (item for item in results if item.model == "affine in s"),
        key=lambda item: item.max_abs_residual,
    )
    best_quartic = min(
        (item for item in results if item.model == "quadratic in s"),
        key=lambda item: item.max_abs_residual,
    )

    fig, axes = plt.subplots(1, 2, figsize=(11, 4.2))
    axes[0].plot(dense, pde_residual(dense, baseline), label=r"iteration 1: $u=2$")
    axes[0].plot(
        dense,
        pde_residual(dense, best_affine.coefficients),
        label="iteration 2: fitted affine",
    )
    axes[0].plot(
        dense,
        pde_residual(dense, best_quartic.coefficients),
        label="iteration 3: fitted quartic",
        linestyle="--",
    )
    axes[0].axhline(0.0, color="black", linewidth=0.8)
    axes[0].set_xlabel(r"$s=\|x\|^2$")
    axes[0].set_ylabel("PDE residual")
    axes[0].set_title("Residual profiles")
    axes[0].legend(fontsize=8)

    perturbations = np.logspace(-10, -1, 100)
    perturbed_rms = []
    for delta in perturbations:
        coefficients = np.array([delta, 2.0 - delta])
        perturbed_rms.append(diagnostics(coefficients)[1])
    axes[1].loglog(perturbations, perturbed_rms)
    axes[1].set_xlabel(r"coefficient perturbation $|a|$ in $a+(2-a)s$")
    axes[1].set_ylabel("10D-volume RMS residual")
    axes[1].set_title("Sensitivity about the exact coefficients")
    axes[1].grid(True, which="both", alpha=0.25)

    fig.tight_layout()
    fig.savefig(OUTPUT_DIR / "residual_diagnostics.png", dpi=180)
    plt.close(fig)


def write_summary(results: list[FitResult]) -> None:
    baseline_metrics = diagnostics(np.array([2.0]))
    best_affine = min(
        (item for item in results if item.model == "affine in s"),
        key=lambda item: item.max_abs_residual,
    )
    best_quartic = min(
        (item for item in results if item.model == "quadratic in s"),
        key=lambda item: item.max_abs_residual,
    )
    lines = [
        "Three-iteration numerical summary",
        (
            f"constant u=2: RMS_s={baseline_metrics[0]:.9e}, "
            f"RMS_volume={baseline_metrics[1]:.9e}, max={baseline_metrics[2]:.9e}"
        ),
        (
            "best affine coefficients [a,b]: "
            f"{np.array2string(best_affine.coefficients, precision=16)}, "
            f"max={best_affine.max_abs_residual:.9e}"
        ),
        (
            "best quartic coefficients [a,b,c]: "
            f"{np.array2string(best_quartic.coefficients, precision=16)}, "
            f"max={best_quartic.max_abs_residual:.9e}"
        ),
        f"number of fitted configurations: {len(results)}",
    ]
    (OUTPUT_DIR / "fit_summary.txt").write_text(
        "\n".join(lines) + "\n", encoding="utf-8"
    )


def write_symbolic_verification() -> None:
    coordinates = sp.symbols("x_0:10", real=True)
    radius_squared = sum(coordinate**2 for coordinate in coordinates)
    u = 2 * radius_squared
    laplacian = sum(sp.diff(u, coordinate, 2) for coordinate in coordinates)
    forcing = -40 + sp.sinh(2 * radius_squared)
    residual = sp.simplify(-laplacian + sp.sinh(u) - forcing)
    boundary_substitution = 1 - sum(
        coordinate**2 for coordinate in coordinates[:-1]
    )
    boundary_value = sp.simplify(u.subs(coordinates[-1] ** 2, boundary_substitution))
    lines = [
        f"u = {u}",
        f"Delta u = {laplacian}",
        f"PDE residual = {residual}",
        f"u at ||x||^2=1 = {boundary_value}",
    ]
    (OUTPUT_DIR / "symbolic_verification.txt").write_text(
        "\n".join(lines) + "\n", encoding="utf-8"
    )


def main() -> None:
    results = run_fits()
    write_csv(results)
    make_residual_plot(results)
    write_summary(results)
    write_symbolic_verification()


if __name__ == "__main__":
    main()
