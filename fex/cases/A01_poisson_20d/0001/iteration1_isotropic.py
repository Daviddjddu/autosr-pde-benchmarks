"""Iteration 1: fit the smallest isotropic quadratic ansatz by collocation."""

from __future__ import annotations

import json
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

DIMENSION = 20
SEED = 20261018
OUTPUT_DIR = Path(__file__).resolve().parent


def boundary_points(count: int, rng: np.random.Generator) -> np.ndarray:
    """Draw points uniformly on randomly selected faces of the hypercube."""
    points = rng.uniform(-1.0, 1.0, size=(count, DIMENSION))
    face_axes = rng.integers(0, DIMENSION, size=count)
    face_signs = rng.choice(np.array([-1.0, 1.0]), size=count)
    points[np.arange(count), face_axes] = face_signs
    return points


def solve_formulations(sum_squares: np.ndarray) -> dict[str, dict[str, float]]:
    """Fit u=a*sum(x_i^2)+c using three equivalent residual formulations."""
    raw_matrix = np.vstack(
        (
            np.array([[2.0 * DIMENSION, 0.0]]),
            np.column_stack((sum_squares, np.ones_like(sum_squares))),
        )
    )
    raw_target = np.concatenate(
        (np.array([float(DIMENSION)]), 0.5 * sum_squares)
    )

    # Normalize both PDE and boundary equations to dimensionless unit targets.
    scaled_matrix = np.vstack(
        (
            np.array([[2.0, 0.0]]),
            np.column_stack((2.0 * np.ones_like(sum_squares), 2.0 / sum_squares)),
        )
    )
    scaled_target = np.ones(sum_squares.size + 1)

    # A staged formulation: determine the coefficients from boundary values only,
    # then independently evaluate the PDE residual.
    boundary_matrix = np.column_stack(
        (sum_squares, np.ones_like(sum_squares))
    )
    boundary_target = 0.5 * sum_squares

    systems = {
        "raw_joint": (raw_matrix, raw_target),
        "dimensionless_joint": (scaled_matrix, scaled_target),
        "boundary_then_pde_check": (boundary_matrix, boundary_target),
    }
    results: dict[str, dict[str, float]] = {}
    for name, (matrix, target) in systems.items():
        coefficients, _, rank, singular_values = np.linalg.lstsq(
            matrix, target, rcond=None
        )
        a, c = coefficients
        boundary_residual = a * sum_squares + c - 0.5 * sum_squares
        pde_residual = DIMENSION - 2.0 * DIMENSION * a
        results[name] = {
            "a": float(a),
            "c": float(c),
            "matrix_rank": int(rank),
            "condition_number": float(singular_values[0] / singular_values[-1]),
            "max_abs_boundary_residual": float(np.max(np.abs(boundary_residual))),
            "pde_residual": float(pde_residual),
        }
    return results


def main() -> None:
    rng = np.random.default_rng(SEED)
    training_points = boundary_points(4_000, rng)
    test_points = boundary_points(10_000, rng)
    results = solve_formulations(np.sum(training_points**2, axis=1))

    test_sum_squares = np.sum(test_points**2, axis=1)
    for result in results.values():
        prediction = result["a"] * test_sum_squares + result["c"]
        error = prediction - 0.5 * test_sum_squares
        result["test_boundary_rmse"] = float(np.sqrt(np.mean(error**2)))
        result["test_boundary_max_abs"] = float(np.max(np.abs(error)))

    metadata = {
        "iteration": 1,
        "candidate": "u(x) = a sum_i x_i^2 + c",
        "dimension": DIMENSION,
        "seed": SEED,
        "training_boundary_points": training_points.shape[0],
        "test_boundary_points": test_points.shape[0],
        "formulations": results,
    }
    (OUTPUT_DIR / "iteration1_metrics.json").write_text(
        json.dumps(metadata, indent=2) + "\n", encoding="utf-8"
    )

    names = list(results)
    coefficient_error = [
        np.hypot(results[name]["a"] - 0.5, results[name]["c"]) for name in names
    ]
    residual = [results[name]["test_boundary_max_abs"] for name in names]
    x_positions = np.arange(len(names))
    fig, axes = plt.subplots(1, 2, figsize=(10, 4))
    axes[0].bar(x_positions, coefficient_error)
    axes[0].set_xticks(x_positions, names, rotation=18, ha="right")
    axes[0].set_yscale("log")
    axes[0].set_ylabel(r"$\sqrt{(a-1/2)^2+c^2}$")
    axes[0].set_title("Coefficient recovery")
    axes[1].bar(x_positions, residual)
    axes[1].set_xticks(x_positions, names, rotation=18, ha="right")
    axes[1].set_yscale("log")
    axes[1].set_ylabel("maximum test boundary error")
    axes[1].set_title("Held-out boundary residual")
    fig.suptitle(r"Iteration 1: $u=a\sum_i x_i^2+c$")
    fig.tight_layout()
    fig.savefig(OUTPUT_DIR / "iteration1_diagnostics.png", dpi=180)
    plt.close(fig)


if __name__ == "__main__":
    main()
