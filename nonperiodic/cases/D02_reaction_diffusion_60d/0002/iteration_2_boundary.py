"""Iteration 2: compare boundary and joint formulations for the cubic basis."""

from __future__ import annotations

import csv
import json
from pathlib import Path

import numpy as np

from iteration_1_polynomial import SEED, D, features, forcing, operator_features

OUT = Path(__file__).resolve().parent


def sampled_faces(rng: np.random.Generator, n: int) -> np.ndarray:
    x = rng.random((n, D))
    axis = rng.integers(0, D, size=n)
    side = rng.integers(0, 2, size=n)
    x[np.arange(n), axis] = side
    return x


def solve_svd(a: np.ndarray, b: np.ndarray) -> tuple[np.ndarray, float]:
    coeff, _, _, singular = np.linalg.lstsq(a, b, rcond=None)
    return coeff, float(singular[0] / singular[-1])


def main() -> None:
    rng = np.random.default_rng(SEED + 1)
    interior = rng.random((1200, D))
    boundary = sampled_faces(rng, 1200)
    a_pde, b_pde = operator_features(interior), forcing(interior)
    a_bc, b_bc = features(boundary), (boundary**3).sum(axis=1)

    formulations: dict[str, tuple[np.ndarray, float]] = {}
    formulations["boundary_only_raw_svd"] = solve_svd(a_bc, b_bc)
    formulations["joint_equal_row_weight_svd"] = solve_svd(
        np.vstack([a_pde, a_bc]), np.concatenate([b_pde, b_bc])
    )

    # Column scaling is algebraically equivalent but improves numerical balance.
    a_joint = np.vstack([a_pde, a_bc])
    b_joint = np.concatenate([b_pde, b_bc])
    scale = np.linalg.norm(a_joint, axis=0)
    theta_scaled, scaled_cond = solve_svd(a_joint / scale, b_joint)
    formulations["joint_column_scaled_svd"] = (theta_scaled / scale, scaled_cond)

    # Sensitivity experiment: perturb both PDE and boundary right-hand sides.
    # The perturbation is diagnostic only; the stated mathematical data are exact.
    noise_sigma = 1e-6
    draws = np.empty((300, 4))
    for draw in range(len(draws)):
        noisy_b = b_joint + rng.normal(0.0, noise_sigma, size=len(b_joint))
        noisy_scaled, _ = solve_svd(a_joint / scale, noisy_b)
        draws[draw] = noisy_scaled / scale
    lower, upper = np.quantile(draws, [0.025, 0.975], axis=0)
    sensitivity = {
        "synthetic_rhs_noise_sigma": noise_sigma,
        "draws": len(draws),
        "coefficient_standard_deviation": np.std(draws, axis=0, ddof=1).tolist(),
        "coefficient_95pct_interval": np.column_stack([lower, upper]).tolist(),
    }

    test_interior = rng.random((5000, D))
    test_boundary = sampled_faces(rng, 5000)
    rows: list[dict[str, float | str]] = []
    for name, (coeff, cond) in formulations.items():
        r_pde = operator_features(test_interior) @ coeff - forcing(test_interior)
        r_bc = features(test_boundary) @ coeff - (test_boundary**3).sum(axis=1)
        rows.append(
            {
                "formulation": name,
                "a0": float(coeff[0]),
                "a1": float(coeff[1]),
                "a2": float(coeff[2]),
                "a3": float(coeff[3]),
                "condition_number": cond,
                "pde_max_abs": float(np.max(np.abs(r_pde))),
                "boundary_max_abs": float(np.max(np.abs(r_bc))),
            }
        )

    with (OUT / "iteration_2_comparison.csv").open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    report = {"formulations": rows, "sensitivity": sensitivity}
    (OUT / "iteration_2_metrics.json").write_text(json.dumps(report, indent=2) + "\n")
    print(json.dumps(report, indent=2))


if __name__ == "__main__":
    main()
