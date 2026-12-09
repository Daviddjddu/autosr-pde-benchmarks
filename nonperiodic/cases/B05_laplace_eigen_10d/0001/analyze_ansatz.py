"""Reproducible diagnostics for the 10D Dirichlet Laplace ground state.

The 10D tensor-product candidates are reduced to high-accuracy 1D
Gauss--Legendre quadrature. Three revisions are compared:

1. f(t) = t(1-t),
2. f_c(t) = t(1-t)[1 + c t(1-t)], fitted three different ways,
3. f(t) = sin(pi t), derived from separation of variables.
"""

from __future__ import annotations

import csv
from dataclasses import dataclass
from functools import cache
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.optimize import minimize_scalar

DIM = 10
ROOT = Path(__file__).resolve().parent


@dataclass(frozen=True)
class Metrics:
    candidate: str
    coefficient: float
    amplitude_10d: float
    rayleigh_lambda: float
    lambda_error: float
    relative_strong_residual: float
    l2_error_to_exact: float
    boundary_max: float


@cache
def nodes_weights(order: int = 256) -> tuple[np.ndarray, np.ndarray]:
    z, w = leggauss(order)
    return (z + 1.0) / 2.0, w / 2.0


def polynomial_profile(
    x: np.ndarray, coefficient: float
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Return f, f', and f'' for t(1-t)[1+c t(1-t)]."""
    h = x * (1.0 - x)
    hp = 1.0 - 2.0 * x
    hpp = -2.0 * np.ones_like(x)
    f = h * (1.0 + coefficient * h)
    fp = hp * (1.0 + 2.0 * coefficient * h)
    fpp = hpp * (1.0 + 2.0 * coefficient * h) + 2.0 * coefficient * hp**2
    return f, fp, fpp


def sine_profile(x: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    f = np.sin(np.pi * x)
    fp = np.pi * np.cos(np.pi * x)
    fpp = -(np.pi**2) * f
    return f, fp, fpp


def tensor_metrics(
    name: str,
    coefficient: float,
    profile: tuple[np.ndarray, np.ndarray, np.ndarray],
    x: np.ndarray,
    w: np.ndarray,
) -> Metrics:
    f, fp, fpp = profile
    mass = float(np.sum(w * f**2))
    energy = float(np.sum(w * fp**2))
    curvature = float(np.sum(w * fpp**2))
    overlap_raw = float(np.sum(w * f * np.sqrt(2.0) * np.sin(np.pi * x)))

    one_d_lambda = energy / mass
    rayleigh_lambda = DIM * one_d_lambda
    # With g=f/sqrt(m), q=-f''/sqrt(m), the 10D best-lambda strong
    # residual is sqrt[d (||q||^2 - <g,q>^2)].
    residual_sq = DIM * max(0.0, curvature / mass - one_d_lambda**2)
    relative_residual = np.sqrt(residual_sq) / rayleigh_lambda
    normalized_overlap = overlap_raw / np.sqrt(mass)
    if np.isclose(normalized_overlap, 1.0, rtol=0.0, atol=1e-12):
        normalized_overlap = 1.0
    l2_error = np.sqrt(max(0.0, 2.0 - 2.0 * normalized_overlap**DIM))
    amplitude = mass ** (-DIM / 2.0)

    endpoints = np.array([0.0, 1.0])
    if name == "exact sine":
        endpoint_values = sine_profile(endpoints)[0]
    else:
        endpoint_values = polynomial_profile(endpoints, coefficient)[0]

    return Metrics(
        candidate=name,
        coefficient=coefficient,
        amplitude_10d=amplitude,
        rayleigh_lambda=rayleigh_lambda,
        lambda_error=rayleigh_lambda - DIM * np.pi**2,
        relative_strong_residual=relative_residual,
        l2_error_to_exact=l2_error,
        boundary_max=float(np.max(np.abs(endpoint_values))),
    )


def objective(coefficient: float, kind: str, order: int) -> float:
    x, w = nodes_weights(order)
    metrics = tensor_metrics(
        "corrected polynomial",
        coefficient,
        polynomial_profile(x, coefficient),
        x,
        w,
    )
    if kind == "rayleigh":
        return metrics.rayleigh_lambda
    if kind == "strong_residual":
        return metrics.relative_strong_residual
    if kind == "l2_to_exact":
        return metrics.l2_error_to_exact
    raise ValueError(f"unknown objective: {kind}")


def fit_coefficient(kind: str, order: int = 256) -> tuple[float, float]:
    result = minimize_scalar(
        objective,
        bounds=(-3.9, 20.0),
        args=(kind, order),
        method="bounded",
        options={"xatol": 1e-13, "maxiter": 1000},
    )
    if not result.success:
        raise RuntimeError(result.message)
    return float(result.x), float(result.fun)


def save_csv(path: Path, rows: list[dict[str, object]]) -> None:
    with path.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def main() -> None:
    x, w = nodes_weights(256)
    fits = []
    for kind in ("rayleigh", "strong_residual", "l2_to_exact"):
        coefficient, value = fit_coefficient(kind)
        fits.append({"objective": kind, "coefficient": coefficient, "objective_value": value})
    save_csv(ROOT / "fitting_objectives.csv", fits)

    c_rayleigh = float(fits[0]["coefficient"])
    candidates = [
        tensor_metrics("quadratic product", 0.0, polynomial_profile(x, 0.0), x, w)
    ]
    for fit in fits:
        coefficient = float(fit["coefficient"])
        fit_name = str(fit["objective"])
        candidates.append(
            tensor_metrics(
                f"corrected polynomial ({fit_name} fit)",
                coefficient,
                polynomial_profile(x, coefficient),
                x,
                w,
            )
        )
    candidates.append(
        tensor_metrics("exact sine", float("nan"), sine_profile(x), x, w)
    )
    rows = [metric.__dict__ for metric in candidates]
    save_csv(ROOT / "candidate_metrics.csv", rows)

    sensitivity_rows: list[dict[str, object]] = []
    for order in (32, 64, 128, 256, 512):
        for kind in ("rayleigh", "strong_residual", "l2_to_exact"):
            coefficient, value = fit_coefficient(kind, order=order)
            sensitivity_rows.append(
                {
                    "quadrature_order": order,
                    "objective": kind,
                    "coefficient": coefficient,
                    "objective_value": value,
                }
            )
    save_csv(ROOT / "quadrature_sensitivity.csv", sensitivity_rows)

    dense_x = np.linspace(0.0, 1.0, 1001)
    fig, axes = plt.subplots(1, 2, figsize=(11, 4.3))
    for label, coefficient in (
        ("quadratic, c=0", 0.0),
        (f"corrected, c={c_rayleigh:.6f}", c_rayleigh),
    ):
        f, _, fpp = polynomial_profile(dense_x, coefficient)
        norm = np.sqrt(np.trapezoid(f**2, dense_x))
        g = f / norm
        local_residual = -fpp / norm - (np.pi**2) * g
        axes[0].plot(dense_x, g, label=label)
        axes[1].plot(dense_x, local_residual, label=label)
    exact_g = np.sqrt(2.0) * np.sin(np.pi * dense_x)
    axes[0].plot(dense_x, exact_g, "k--", label="exact $\\sqrt{2}\\sin(\\pi x)$")
    axes[1].axhline(0.0, color="k", linewidth=1, linestyle="--", label="exact sine")
    axes[0].set(xlabel="$x$", ylabel="normalized 1D factor", title="Successive factor ansatzes")
    axes[1].set(
        xlabel="$x$",
        ylabel="$-g''-\\pi^2g$",
        title="1D strong residual at exact eigenvalue",
    )
    for axis in axes:
        axis.grid(alpha=0.25)
        axis.legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(ROOT / "ansatz_diagnostics.png", dpi=180)
    plt.close(fig)

    exact = candidates[-1]
    checks = {
        "normalization_amplitude_error": abs(exact.amplitude_10d - 32.0),
        "eigenvalue_error": abs(exact.rayleigh_lambda - 10.0 * np.pi**2),
        "relative_strong_residual": exact.relative_strong_residual,
        "boundary_max": exact.boundary_max,
        "l2_error_to_exact": exact.l2_error_to_exact,
    }
    if max(checks.values()) > 2e-7:
        raise AssertionError(checks)
    print("Three iterations evaluated successfully.")
    print("Fits:", fits)
    print("Candidates:")
    for row in rows:
        print(row)
    print("Exact checks:", checks)


if __name__ == "__main__":
    main()
