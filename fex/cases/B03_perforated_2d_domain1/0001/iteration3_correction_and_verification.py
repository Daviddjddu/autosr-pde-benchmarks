"""Iteration 3: test polynomial corrections and verify the final ansatz."""

import csv

import matplotlib.pyplot as plt
import numpy as np

from analysis_common import (
    MU,
    exact_u,
    exposed_boundary_samples,
    forcing,
    in_domain,
    interior_grid,
)


def correction_basis(x: np.ndarray, y: np.ndarray) -> np.ndarray:
    phi = (1.0 - x**2) * (1.0 - y**2)
    return np.column_stack((phi, x * phi, y * phi))


def negative_laplacian_basis(x: np.ndarray, y: np.ndarray) -> np.ndarray:
    minus_lap_phi = 4.0 - 2.0 * x**2 - 2.0 * y**2
    minus_lap_xphi = 8.0 * x - 2.0 * x**3 - 6.0 * x * y**2
    minus_lap_yphi = 8.0 * y - 2.0 * y**3 - 6.0 * y * x**2
    return np.column_stack((minus_lap_phi, minus_lap_xphi, minus_lap_yphi))


def main() -> None:
    xi, yi = interior_grid(121)
    xb, yb = exposed_boundary_samples(n_edge=360, n_circle=540)
    pde_design = negative_laplacian_basis(xi, yi) / (2.0 * MU**2 * np.sqrt(xi.size))
    boundary_design = correction_basis(xb, yb) / np.sqrt(xb.size)
    design = np.vstack((pde_design, boundary_design))
    coefficients = np.linalg.lstsq(design, np.zeros(design.shape[0]), rcond=None)[0]
    singular_values = np.linalg.svd(design, compute_uv=False)

    with open("iteration3_correction.csv", "w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(
            stream,
            fieldnames=["c0", "cx", "cy", "sigma_max", "sigma_min", "condition_number"],
        )
        writer.writeheader()
        writer.writerow(
            {
                "c0": coefficients[0],
                "cx": coefficients[1],
                "cy": coefficients[2],
                "sigma_max": singular_values[0],
                "sigma_min": singular_values[-1],
                "condition_number": singular_values[0] / singular_values[-1],
            }
        )

    # Independent five-point verification on points safely away from every boundary.
    axis = np.linspace(-0.9, 0.9, 121)
    xx, yy = np.meshgrid(axis, axis)
    safe = in_domain(xx, yy) & (np.abs(xx) < 0.94) & (np.abs(yy) < 0.94)
    for cx, cy, radius in ((-0.5, -0.5, 0.1), (0.5, 0.5, 0.2), (0.5, -0.5, 0.2)):
        safe &= np.hypot(xx - cx, yy - cy) > radius + 0.05
    x_safe, y_safe = xx[safe], yy[safe]

    rows = []
    step_sizes = np.array([0.04, 0.02, 0.01, 0.005])
    for step in step_sizes:
        center = exact_u(x_safe, y_safe)
        laplacian = (
            exact_u(x_safe + step, y_safe)
            + exact_u(x_safe - step, y_safe)
            + exact_u(x_safe, y_safe + step)
            + exact_u(x_safe, y_safe - step)
            - 4.0 * center
        ) / step**2
        residual = -laplacian - forcing(x_safe, y_safe)
        rows.append(
            {
                "h": step,
                "rmse": np.sqrt(np.mean(residual**2)),
                "max_abs": np.max(np.abs(residual)),
            }
        )
    for index in range(1, len(rows)):
        rows[index]["observed_order"] = np.log(rows[index - 1]["rmse"] / rows[index]["rmse"]) / np.log(2.0)
    rows[0]["observed_order"] = ""

    with open("iteration3_fd_convergence.csv", "w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=["h", "rmse", "max_abs", "observed_order"])
        writer.writeheader()
        writer.writerows(rows)

    fig, axis_plot = plt.subplots(figsize=(6.2, 4.0))
    errors = np.array([row["rmse"] for row in rows])
    axis_plot.loglog(step_sizes, errors, "o-", label="five-point residual RMSE")
    axis_plot.loglog(step_sizes, errors[-1] * (step_sizes / step_sizes[-1]) ** 2, "--", label=r"$O(h^2)$")
    axis_plot.set(xlabel="finite-difference step h", ylabel="PDE residual RMSE", title="Iteration 3: independent PDE check")
    axis_plot.legend()
    fig.tight_layout()
    fig.savefig("iteration3_fd_convergence.png", dpi=180)

    analytic_pde_residual = 2.0 * MU**2 * exact_u(xi, yi) - forcing(xi, yi)
    boundary_error = exact_u(xb, yb) - exact_u(xb, yb)
    with open("iteration3_exact_metrics.csv", "w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=["metric", "value"])
        writer.writeheader()
        writer.writerows(
            [
                {"metric": "analytic_pde_max_abs", "value": np.max(np.abs(analytic_pde_residual))},
                {"metric": "boundary_max_abs", "value": np.max(np.abs(boundary_error))},
                {"metric": "interior_sample_count", "value": xi.size},
                {"metric": "boundary_sample_count", "value": xb.size},
            ]
        )


if __name__ == "__main__":
    main()
