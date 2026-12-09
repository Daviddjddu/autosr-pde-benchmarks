"""Iteration 2: stress-test with an anisotropic diagonal quadratic model."""

from __future__ import annotations

import csv
import json
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

DIMENSION = 20
SEED = 20261018
OUTPUT_DIR = Path(__file__).resolve().parent


def boundary_points(count: int, rng: np.random.Generator) -> np.ndarray:
    points = rng.uniform(-1.0, 1.0, size=(count, DIMENSION))
    face_axes = rng.integers(0, DIMENSION, size=count)
    face_signs = rng.choice(np.array([-1.0, 1.0]), size=count)
    points[np.arange(count), face_axes] = face_signs
    return points


def feature_matrix(points: np.ndarray) -> np.ndarray:
    """Features for c + sum l_i*x_i + sum q_i*x_i^2."""
    return np.column_stack((np.ones(points.shape[0]), points, points**2))


def fit_systems(points: np.ndarray) -> dict[str, dict[str, object]]:
    features = feature_matrix(points)
    targets = 0.5 * np.sum(points**2, axis=1)

    pde_row = np.zeros((1, 1 + 2 * DIMENSION))
    pde_row[0, 1 + DIMENSION :] = 2.0
    raw_matrix = np.vstack((pde_row, features))
    raw_target = np.concatenate((np.array([float(DIMENSION)]), targets))

    # Relative boundary residual plus a dimensionless PDE equation.
    scaled_features = features / targets[:, None]
    scaled_pde = pde_row / DIMENSION
    scaled_matrix = np.vstack((scaled_pde, scaled_features))
    scaled_target = np.ones(points.shape[0] + 1)

    systems = {
        "raw_joint": (raw_matrix, raw_target),
        "relative_joint": (scaled_matrix, scaled_target),
        "boundary_then_pde_check": (features, targets),
    }
    results: dict[str, dict[str, object]] = {}
    for name, (matrix, target) in systems.items():
        coefficients, _, rank, singular_values = np.linalg.lstsq(
            matrix, target, rcond=None
        )
        results[name] = {
            "coefficients": coefficients,
            "matrix_rank": int(rank),
            "condition_number": float(singular_values[0] / singular_values[-1]),
        }
    return results


def main() -> None:
    rng = np.random.default_rng(SEED)
    training_points = boundary_points(8_000, rng)
    test_points = boundary_points(20_000, rng)
    results = fit_systems(training_points)

    test_features = feature_matrix(test_points)
    test_target = 0.5 * np.sum(test_points**2, axis=1)
    serializable_results: dict[str, dict[str, object]] = {}
    for name, result in results.items():
        coefficients = np.asarray(result["coefficients"])
        constant = coefficients[0]
        linear = coefficients[1 : 1 + DIMENSION]
        quadratic = coefficients[1 + DIMENSION :]
        test_error = test_features @ coefficients - test_target
        pde_residual = DIMENSION - 2.0 * np.sum(quadratic)
        serializable_results[name] = {
            "matrix_rank": result["matrix_rank"],
            "condition_number": result["condition_number"],
            "constant": float(constant),
            "max_abs_linear_coefficient": float(np.max(np.abs(linear))),
            "max_abs_quadratic_error": float(np.max(np.abs(quadratic - 0.5))),
            "pde_residual": float(pde_residual),
            "test_boundary_rmse": float(np.sqrt(np.mean(test_error**2))),
            "test_boundary_max_abs": float(np.max(np.abs(test_error))),
        }

    metadata = {
        "iteration": 2,
        "candidate": "u(x) = c + sum_i l_i x_i + sum_i q_i x_i^2",
        "dimension": DIMENSION,
        "seed": SEED,
        "parameter_count": 1 + 2 * DIMENSION,
        "training_boundary_points": training_points.shape[0],
        "test_boundary_points": test_points.shape[0],
        "formulations": serializable_results,
    }
    (OUTPUT_DIR / "iteration2_metrics.json").write_text(
        json.dumps(metadata, indent=2) + "\n", encoding="utf-8"
    )

    with (OUTPUT_DIR / "iteration2_coefficients.csv").open(
        "w", encoding="utf-8", newline=""
    ) as stream:
        writer = csv.writer(stream)
        writer.writerow(["formulation", "coefficient", "index", "value"])
        for name, result in results.items():
            coefficients = np.asarray(result["coefficients"])
            writer.writerow([name, "constant", "", coefficients[0]])
            for index, value in enumerate(coefficients[1 : 1 + DIMENSION]):
                writer.writerow([name, "linear", index, value])
            for index, value in enumerate(coefficients[1 + DIMENSION :]):
                writer.writerow([name, "quadratic", index, value])

    fig, axes = plt.subplots(2, 1, figsize=(9, 7), sharex=True)
    indices = np.arange(DIMENSION)
    for name, result in results.items():
        coefficients = np.asarray(result["coefficients"])
        axes[0].plot(
            indices,
            coefficients[1 : 1 + DIMENSION],
            marker="o",
            markersize=3,
            label=name,
        )
        axes[1].plot(
            indices,
            coefficients[1 + DIMENSION :] - 0.5,
            marker="o",
            markersize=3,
            label=name,
        )
    axes[0].axhline(0.0, color="black", linewidth=0.8)
    axes[0].set_ylabel(r"linear coefficient $l_i$")
    axes[0].set_title("Spurious anisotropy and odd terms")
    axes[1].axhline(0.0, color="black", linewidth=0.8)
    axes[1].set_xlabel("coordinate index")
    axes[1].set_ylabel(r"quadratic error $q_i-1/2$")
    axes[1].legend(fontsize=8)
    fig.suptitle(r"Iteration 2: $u=c+\sum_i l_i x_i+\sum_i q_i x_i^2$")
    fig.tight_layout()
    fig.savefig(OUTPUT_DIR / "iteration2_diagnostics.png", dpi=180)
    plt.close(fig)


if __name__ == "__main__":
    main()
