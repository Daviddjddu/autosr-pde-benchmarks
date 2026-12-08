"""Reproducible ansatz comparison for the 10D Dirichlet Laplacian.

The calculation exploits tensor-product structure, so all norms and PDE
residuals are evaluated from high-accuracy one-dimensional quadrature rather
than an infeasible ten-dimensional grid.
"""

from __future__ import annotations

import csv
import json
from dataclasses import asdict, dataclass
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.optimize import minimize_scalar

DIMENSION = 10
QUADRATURE_ORDER = 400
OUTDIR = Path(__file__).resolve().parent


@dataclass(frozen=True)
class Metrics:
    name: str
    parameter_a: float | None
    one_dimensional_norm_sq: float
    tensor_normalization: float
    rayleigh_lambda: float
    lambda_relative_error: float
    residual_l2: float
    relative_residual: float
    minimum_1d_factor: float
    endpoint_max_abs: float


nodes, weights = leggauss(QUADRATURE_ORDER)
xq = (nodes + 1.0) / 2.0
wq = weights / 2.0
EXACT_LAMBDA = DIMENSION * np.pi**2


def polynomial_factor(x: np.ndarray, a: float = 0.0) -> tuple[np.ndarray, ...]:
    """Return q, q', q'' for q=x(1-x)[1+a*x(1-x)]."""
    s = x * (1.0 - x)
    sp = 1.0 - 2.0 * x
    q = s * (1.0 + a * s)
    qp = sp * (1.0 + 2.0 * a * s)
    qpp = -2.0 * (1.0 + 2.0 * a * s) + 2.0 * a * sp**2
    return q, qp, qpp


def sine_factor(x: np.ndarray) -> tuple[np.ndarray, ...]:
    q = np.sin(np.pi * x)
    qp = np.pi * np.cos(np.pi * x)
    qpp = -(np.pi**2) * q
    return q, qp, qpp


def factor_moments(
    values: tuple[np.ndarray, np.ndarray, np.ndarray],
) -> tuple[float, float, float]:
    q, qp, qpp = values
    norm_sq = float(np.dot(wq, q**2))
    energy = float(np.dot(wq, qp**2))
    second_derivative_sq = float(np.dot(wq, qpp**2))
    return norm_sq, energy, second_derivative_sq


def objectives(a: float) -> tuple[float, float]:
    values = polynomial_factor(xq, a)
    q, _, qpp = values
    norm_sq, energy, _ = factor_moments(values)
    mu = energy / norm_sq
    rayleigh = DIMENSION * mu
    # For normalized product u=prod(q_i/sqrt(I0)), the summands in -Delta u
    # have identical means mu. Integrating (-q''-mu*q)^2 directly avoids
    # cancellation when the factor is an exact eigenfunction.
    residual_sq = DIMENSION * float(np.dot(wq, (-qpp - mu * q) ** 2)) / norm_sq
    return rayleigh, residual_sq


def evaluate(
    name: str,
    values: tuple[np.ndarray, np.ndarray, np.ndarray],
    parameter_a: float | None,
) -> Metrics:
    q, _, qpp = values
    norm_sq, energy, _ = factor_moments(values)
    mu = energy / norm_sq
    eigenvalue = DIMENSION * mu
    residual_sq = DIMENSION * float(np.dot(wq, (-qpp - mu * q) ** 2)) / norm_sq
    residual = float(np.sqrt(residual_sq))
    q_dense = (
        polynomial_factor(np.linspace(0.0, 1.0, 2001), parameter_a or 0.0)[0]
        if parameter_a is not None
        else sine_factor(np.linspace(0.0, 1.0, 2001))[0]
    )
    q_end = values[0]
    # Evaluate endpoints explicitly; quadrature nodes exclude them.
    endpoint_values = (
        polynomial_factor(np.array([0.0, 1.0]), parameter_a or 0.0)[0]
        if parameter_a is not None
        else sine_factor(np.array([0.0, 1.0]))[0]
    )
    return Metrics(
        name=name,
        parameter_a=parameter_a,
        one_dimensional_norm_sq=norm_sq,
        tensor_normalization=norm_sq ** (-DIMENSION / 2.0),
        rayleigh_lambda=eigenvalue,
        lambda_relative_error=(eigenvalue - EXACT_LAMBDA) / EXACT_LAMBDA,
        residual_l2=residual,
        relative_residual=residual / eigenvalue,
        minimum_1d_factor=float(min(np.min(q_dense), np.min(q_end))),
        endpoint_max_abs=float(np.max(np.abs(endpoint_values))),
    )


def write_metrics(rows: list[Metrics]) -> None:
    with (OUTDIR / "candidate_metrics.csv").open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(asdict(rows[0])))
        writer.writeheader()
        writer.writerows(asdict(row) for row in rows)


def make_profile_plot(a_rayleigh: float, a_residual: float) -> None:
    x = np.linspace(0.0, 1.0, 1001)
    profiles = [
        ("quadratic envelope", polynomial_factor(x, 0.0)[0]),
        (
            f"quartic, Rayleigh fit (a={a_rayleigh:.6g})",
            polynomial_factor(x, a_rayleigh)[0],
        ),
        (
            f"quartic, residual fit (a={a_residual:.6g})",
            polynomial_factor(x, a_residual)[0],
        ),
        ("exact sine", sine_factor(x)[0]),
    ]
    fig, ax = plt.subplots(figsize=(7.2, 4.6))
    for label, q in profiles:
        q_norm = np.sqrt(np.trapezoid(q**2, x))
        ax.plot(x, q / q_norm, label=label)
    ax.set(
        xlabel="$x$",
        ylabel="normalized 1D factor",
        title="Successive separable factors",
    )
    ax.grid(alpha=0.25)
    ax.legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(OUTDIR / "factor_profiles.png", dpi=180)
    plt.close(fig)


def make_objective_plot(a_rayleigh: float, a_residual: float) -> None:
    grid = np.linspace(-3.5, 25.0, 500)
    vals = np.array([objectives(float(a)) for a in grid])
    fig, axes = plt.subplots(1, 2, figsize=(9.2, 3.8))
    axes[0].plot(grid, vals[:, 0])
    axes[0].axhline(EXACT_LAMBDA, color="black", ls="--", lw=1, label="exact")
    axes[0].axvline(a_rayleigh, color="tab:red", ls=":", label="minimum")
    axes[0].set(xlabel="$a$", ylabel="Rayleigh quotient", title="Variational objective")
    axes[0].legend(fontsize=8)
    axes[1].semilogy(grid, np.sqrt(np.maximum(vals[:, 1], 1e-30)))
    axes[1].axvline(a_residual, color="tab:red", ls=":", label="minimum")
    axes[1].set(
        xlabel="$a$",
        ylabel="$||(-\\Delta-\\lambda)u||_2$",
        title="Strong residual objective",
    )
    axes[1].legend(fontsize=8)
    for ax in axes:
        ax.grid(alpha=0.25)
    fig.tight_layout()
    fig.savefig(OUTDIR / "quartic_objectives.png", dpi=180)
    plt.close(fig)


def main() -> None:
    rayleigh_fit = minimize_scalar(
        lambda a: objectives(float(a))[0], bounds=(-3.9, 50.0), method="bounded"
    )
    residual_fit = minimize_scalar(
        lambda a: objectives(float(a))[1], bounds=(-3.9, 50.0), method="bounded"
    )
    if not rayleigh_fit.success or not residual_fit.success:
        raise RuntimeError("A scalar fit did not converge")
    a_rayleigh = float(rayleigh_fit.x)
    a_residual = float(residual_fit.x)

    rows = [
        evaluate("quadratic", polynomial_factor(xq, 0.0), 0.0),
        evaluate(
            "quartic_rayleigh",
            polynomial_factor(xq, a_rayleigh),
            a_rayleigh,
        ),
        evaluate(
            "quartic_residual",
            polynomial_factor(xq, a_residual),
            a_residual,
        ),
        evaluate("exact_sine", sine_factor(xq), None),
    ]
    write_metrics(rows)
    make_profile_plot(a_rayleigh, a_residual)
    make_objective_plot(a_rayleigh, a_residual)

    # Sensitivity of the exact family to the discrete mode number. Every
    # integer n obeys both endpoints, but only n=1 is positive in the interior
    # and minimizes the eigenvalue.
    modes = [
        {
            "n": n,
            "lambda": DIMENSION * (n * np.pi) ** 2,
            "interior_nodes_per_axis": n - 1,
        }
        for n in range(1, 5)
    ]
    summary = {
        "dimension": DIMENSION,
        "exact_lambda": EXACT_LAMBDA,
        "rayleigh_fit": {"a": a_rayleigh, "objective": float(rayleigh_fit.fun)},
        "residual_fit": {"a": a_residual, "objective_sq": float(residual_fit.fun)},
        "modes": modes,
        "quadrature_order": QUADRATURE_ORDER,
    }
    (OUTDIR / "fit_summary.json").write_text(json.dumps(summary, indent=2) + "\n")

    print(json.dumps(summary, indent=2))
    for row in rows:
        print(asdict(row))


if __name__ == "__main__":
    main()
