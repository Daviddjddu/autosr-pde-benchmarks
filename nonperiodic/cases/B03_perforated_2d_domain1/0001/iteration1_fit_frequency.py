"""Iteration 1: fit amplitude and frequency in a separable sine ansatz."""

import csv

import matplotlib.pyplot as plt
import numpy as np
from scipy.optimize import least_squares

from analysis_common import MU, exact_u, exposed_boundary_samples, interior_grid


def residual(parameters: np.ndarray, xi: np.ndarray, yi: np.ndarray, xb: np.ndarray, yb: np.ndarray) -> np.ndarray:
    amplitude, wave_number = parameters
    trial_i = amplitude * np.sin(wave_number * xi) * np.sin(wave_number * yi)
    pde_scaled = (2.0 * wave_number**2 * trial_i - 2.0 * MU**2 * exact_u(xi, yi)) / (2.0 * MU**2)
    trial_b = amplitude * np.sin(wave_number * xb) * np.sin(wave_number * yb)
    boundary = trial_b - exact_u(xb, yb)
    # Equalize the two data classes rather than letting the denser interior dominate.
    return np.concatenate((pde_scaled / np.sqrt(xi.size), boundary / np.sqrt(xb.size)))


def main() -> None:
    xi, yi = interior_grid(91)
    xb, yb = exposed_boundary_samples()
    starts = [(0.7, 0.90 * MU), (1.2, 0.97 * MU), (0.9, 1.04 * MU), (-0.5, 1.25 * MU)]
    rows = []
    for amplitude0, wave_number0 in starts:
        fit = least_squares(
            residual,
            np.array([amplitude0, wave_number0]),
            args=(xi, yi, xb, yb),
            bounds=([-2.0, 0.5 * MU], [2.0, 1.5 * MU]),
            xtol=1e-14,
            ftol=1e-14,
            gtol=1e-14,
            max_nfev=2000,
        )
        rows.append(
            {
                "A_start": amplitude0,
                "k_start_over_mu": wave_number0 / MU,
                "A_fit": fit.x[0],
                "k_fit_over_mu": fit.x[1] / MU,
                "cost": fit.cost,
                "optimality": fit.optimality,
                "nfev": fit.nfev,
            }
        )

    with open("iteration1_multistart.csv", "w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=rows[0].keys())
        writer.writeheader()
        writer.writerows(rows)

    k_grid = np.linspace(0.75 * MU, 1.25 * MU, 241)
    costs = []
    for wave_number in k_grid:
        # For every k, eliminate A by a scalar linear least-squares solve.
        response = -residual(np.array([0.0, wave_number]), xi, yi, xb, yb)
        column = residual(np.array([1.0, wave_number]), xi, yi, xb, yb) + response
        amplitude = np.dot(column, response) / np.dot(column, column)
        costs.append(0.5 * np.dot(column * amplitude - response, column * amplitude - response))

    fig, axis = plt.subplots(figsize=(6.2, 4.0))
    axis.semilogy(k_grid / MU, np.maximum(costs, 1e-30))
    axis.axvline(1.0, color="black", linestyle="--", linewidth=1, label=r"$k=\mu$")
    axis.set(xlabel=r"$k/\mu$", ylabel="profiled combined cost", title="Iteration 1: frequency identifiability")
    axis.legend()
    fig.tight_layout()
    fig.savefig("iteration1_frequency_profile.png", dpi=180)


if __name__ == "__main__":
    main()
