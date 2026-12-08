"""Iteration 2: compare fitting formulations after fixing the forced frequency."""

import csv

import numpy as np
from scipy.optimize import least_squares

from analysis_common import MU, exact_u, exposed_boundary_samples, interior_grid


def main() -> None:
    xi, yi = interior_grid(111)
    xb, yb = exposed_boundary_samples(n_edge=300, n_circle=480)
    shape_i = exact_u(xi, yi)
    shape_b = exact_u(xb, yb)

    # Residuals normalized to u-units; raw PDE fitting is also shown for conditioning.
    residual_sets = {
        "PDE normalized": (shape_i[:, None], shape_i),
        "boundary": (shape_b[:, None], shape_b),
        "balanced combined": (
            np.concatenate((shape_i / np.sqrt(xi.size), shape_b / np.sqrt(xb.size)))[:, None],
            np.concatenate((shape_i / np.sqrt(xi.size), shape_b / np.sqrt(xb.size))),
        ),
        "raw PDE + boundary": (
            np.concatenate((2.0 * MU**2 * shape_i, shape_b))[:, None],
            np.concatenate((2.0 * MU**2 * shape_i, shape_b)),
        ),
    }

    rng = np.random.default_rng(20261018)
    rows = []
    for name, (design, target) in residual_sets.items():
        linear_a = float(np.linalg.lstsq(design, target, rcond=None)[0][0])
        robust = least_squares(
            lambda parameter, matrix=design, observations=target: (
                matrix[:, 0] * parameter[0] - observations
            ),
            np.array([0.8]),
            loss="soft_l1",
            f_scale=1e-3,
            xtol=1e-14,
            ftol=1e-14,
            gtol=1e-14,
        )
        noisy_estimates = []
        target_scale = max(float(np.std(target)), 1e-12)
        for _ in range(200):
            noisy_target = target + rng.normal(0.0, 1e-4 * target_scale, target.size)
            noisy_estimates.append(float(np.linalg.lstsq(design, noisy_target, rcond=None)[0][0]))
        prediction = design[:, 0] * linear_a
        rows.append(
            {
                "formulation": name,
                "A_linear": linear_a,
                "A_robust": robust.x[0],
                "rmse_native": np.sqrt(np.mean((prediction - target) ** 2)),
                "noise_sd_A": np.std(noisy_estimates, ddof=1),
            }
        )

    with open("iteration2_formulations.csv", "w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=rows[0].keys())
        writer.writeheader()
        writer.writerows(rows)


if __name__ == "__main__":
    main()
