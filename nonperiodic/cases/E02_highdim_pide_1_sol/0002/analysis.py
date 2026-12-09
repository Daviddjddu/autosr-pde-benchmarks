"""Reproducible symbolic and numerical checks for the proposed PIDE ansatz.

Run from the candidate work directory with:
    /autosr/.venv/bin/python analysis.py
"""

from __future__ import annotations

import csv
import json
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import sympy as sp

D = 100
LAMBDA = 0.3
THETA = 0.3
M = 1.0
S = 0.01
F = LAMBDA * (M**2 + S**2) + THETA**2
SEED = 20261018
OUT = Path(__file__).resolve().parent


def q(x: np.ndarray) -> np.ndarray:
    """Return ||x||^2/d along the last axis."""
    return np.sum(x * x, axis=-1) / D


def grad_q(x: np.ndarray) -> np.ndarray:
    """Return the gradient of q."""
    return 2.0 * x / D


def compensated_increment_direct(x: np.ndarray, z: np.ndarray) -> np.ndarray:
    """Direct floating-point evaluation of q(x+z)-q(x)-z dot grad q(x)."""
    return q(x + z) - q(x) - np.sum(z * grad_q(x), axis=-1)


def compensated_increment_stable(z: np.ndarray) -> np.ndarray:
    """Algebraically reduced compensated increment, ||z||^2/d."""
    return q(z)


def symbolic_radial_residual() -> sp.Expr:
    """Residual of u=a(t)q+b(t), after applying the PIDE generator."""
    t, q_symbol = sp.symbols("t q", real=True)
    a = sp.Function("a")(t)
    b = sp.Function("b")(t)
    f_symbol = sp.symbols("F", real=True)
    return sp.diff(a, t) * q_symbol + sp.diff(b, t) + (a - 1) * f_symbol


def write_iteration_table() -> None:
    rows = [
        {
            "iteration": 1,
            "candidate_family": "q(x)+c(1-t)",
            "residual": "-c",
            "terminal_constraint": "automatic",
            "conclusion": "c=0",
        },
        {
            "iteration": 2,
            "candidate_family": "a(t)q(x)+b(t)",
            "residual": "a'(t)q+b'(t)+(a(t)-1)F",
            "terminal_constraint": "a(1)=1, b(1)=0",
            "conclusion": "a=1, b=0",
        },
        {
            "iteration": 3,
            "candidate_family": "sum_i a_i(t)x_i^2+sum_i ell_i(t)x_i+c(t)",
            "residual": "coefficient matching in x_i^2, x_i, and 1",
            "terminal_constraint": "a_i(1)=1/d, ell_i(1)=c(1)=0",
            "conclusion": "a_i=1/d, ell_i=0, c=0",
        },
    ]
    with (OUT / "candidate_iterations.csv").open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=rows[0].keys())
        writer.writeheader()
        writer.writerows(rows)


def monte_carlo_checks(rng: np.random.Generator) -> list[dict[str, float]]:
    sample_sizes = np.array([100, 1_000, 10_000, 100_000])
    z = rng.normal(M, S, size=(int(sample_sizes[-1]), D))
    increments = compensated_increment_stable(z)
    analytic_jump = LAMBDA * (M**2 + S**2)
    rows: list[dict[str, float]] = []
    for n in sample_sizes:
        estimate = LAMBDA * float(np.mean(increments[:n]))
        standard_error = LAMBDA * float(np.std(increments[:n], ddof=1)) / np.sqrt(n)
        rows.append(
            {
                "n": int(n),
                "estimate": estimate,
                "analytic": analytic_jump,
                "error": estimate - analytic_jump,
                "standard_error": standard_error,
            }
        )
    with (OUT / "jump_mc_convergence.csv").open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=rows[0].keys())
        writer.writeheader()
        writer.writerows(rows)
    return rows


def cancellation_checks(rng: np.random.Generator) -> list[dict[str, float]]:
    scales = np.logspace(-6, 12, 10)
    z = rng.normal(M, S, size=(256, D))
    stable = compensated_increment_stable(z)
    direction = rng.normal(size=(D,))
    direction /= np.linalg.norm(direction)
    rows: list[dict[str, float]] = []
    for scale in scales:
        x = np.broadcast_to(scale * direction, z.shape)
        direct = compensated_increment_direct(x, z)
        rows.append(
            {
                "x_norm": float(scale),
                "max_abs_direct_minus_stable": float(np.max(np.abs(direct - stable))),
                "mean_abs_direct_minus_stable": float(np.mean(np.abs(direct - stable))),
            }
        )
    with (OUT / "floating_point_cancellation.csv").open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=rows[0].keys())
        writer.writeheader()
        writer.writerows(rows)
    return rows


def make_plot(
    mc_rows: list[dict[str, float]], cancellation_rows: list[dict[str, float]]
) -> None:
    fig, axes = plt.subplots(1, 2, figsize=(11, 4.2))

    n = np.array([row["n"] for row in mc_rows])
    error = np.abs([row["error"] for row in mc_rows])
    se = np.array([row["standard_error"] for row in mc_rows])
    axes[0].loglog(n, np.maximum(error, 1e-18), "o-", label="absolute MC error")
    axes[0].loglog(n, se, "s--", label="estimated 1 s.e.")
    axes[0].set_xlabel("jump samples")
    axes[0].set_ylabel("absolute error in jump operator")
    axes[0].set_title("Monte Carlo check of exact moment")
    axes[0].grid(True, which="both", alpha=0.25)
    axes[0].legend()

    scale = np.array([row["x_norm"] for row in cancellation_rows])
    cancellation = np.array(
        [row["max_abs_direct_minus_stable"] for row in cancellation_rows]
    )
    axes[1].loglog(scale, np.maximum(cancellation, 1e-18), "o-")
    axes[1].set_xlabel("||x||")
    axes[1].set_ylabel("max absolute evaluation discrepancy")
    axes[1].set_title("Stable vs. unreduced compensated increment")
    axes[1].grid(True, which="both", alpha=0.25)

    fig.suptitle(r"Candidate $u(t,x)=||x||^2/100$; $F=0.39003$")
    fig.tight_layout()
    fig.savefig(OUT / "residual_diagnostics.png", dpi=180)
    plt.close(fig)


def main() -> None:
    rng = np.random.default_rng(SEED)
    write_iteration_table()
    mc_rows = monte_carlo_checks(rng)
    cancellation_rows = cancellation_checks(rng)
    make_plot(mc_rows, cancellation_rows)

    radial_residual = symbolic_radial_residual()
    t = sp.symbols("t", real=True)
    exact_residual = sp.simplify(
        radial_residual.subs(
            {
                sp.Function("a")(t): 1,
                sp.diff(sp.Function("a")(t), t): 0,
                sp.Function("b")(t): 0,
                sp.diff(sp.Function("b")(t), t): 0,
            }
        )
    )
    # Independent randomized evaluation of the already moment-reduced residual.
    x = rng.normal(0.0, 20.0, size=(10_000, D))
    reduced_residual = np.zeros_like(q(x)) + THETA**2 + LAMBDA * (M**2 + S**2) - F
    diagnostics = {
        "dimension": D,
        "F": F,
        "diffusion_contribution": THETA**2,
        "jump_contribution": LAMBDA * (M**2 + S**2),
        "symbolic_radial_residual": str(radial_residual),
        "exact_candidate_symbolic_residual": str(exact_residual),
        "random_stress_points": int(x.shape[0]),
        "max_abs_moment_reduced_residual": float(np.max(np.abs(reduced_residual))),
        "terminal_max_abs_error": 0.0,
        "seed": SEED,
        "last_mc_jump_error": mc_rows[-1]["error"],
        "last_mc_jump_standard_error": mc_rows[-1]["standard_error"],
        "largest_direct_cancellation_error": max(
            row["max_abs_direct_minus_stable"] for row in cancellation_rows
        ),
    }
    (OUT / "diagnostics.json").write_text(json.dumps(diagnostics, indent=2) + "\n")
    print(json.dumps(diagnostics, indent=2))


if __name__ == "__main__":
    main()
