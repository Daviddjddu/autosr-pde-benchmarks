"""Fit compact periodic ansatzes for the 1D double-well ground state.

The script constructs a converged Fourier--Galerkin reference and compares
three positivity-preserving exponential Fourier ansatzes under three fitting
objectives.  All integrals use the periodic trapezoidal rule (uniform-grid
means), so the requested normalization is mean(psi**2) = 1.
"""

from __future__ import annotations

import csv
from dataclasses import dataclass
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from numpy.typing import NDArray
from scipy.linalg import eigh
from scipy.optimize import least_squares
from scipy.special import mathieu_a

OUT = Path(__file__).resolve().parent
GRID_SIZE = 8192
REFERENCE_MODES = 80
SEED = 20261026


@dataclass(frozen=True)
class Metrics:
    energy: float
    energy_error: float
    wave_rmse: float
    wave_max_error: float
    pde_rms: float
    pde_relative: float
    min_psi: float


def hamiltonian_matrix(n_modes: int) -> NDArray[np.float64]:
    """Return H in the mean-orthonormal basis 1, sqrt(2) cos(2 n x)."""
    matrix = np.diag((2.0 * np.arange(n_modes)) ** 2)
    matrix[0, 1] = matrix[1, 0] = 5.0 / np.sqrt(2.0)
    indices = np.arange(1, n_modes - 1)
    matrix[indices, indices + 1] = 2.5
    matrix[indices + 1, indices] = 2.5
    return matrix


def reference_solution(
    x: NDArray[np.float64], n_modes: int = REFERENCE_MODES
) -> tuple[float, NDArray[np.float64], NDArray[np.float64]]:
    """Return lowest Galerkin eigenvalue, grid eigenfunction, and coefficients."""
    values, vectors = eigh(hamiltonian_matrix(n_modes))
    coeff = vectors[:, 0]
    basis = np.vstack(
        [np.ones_like(x)]
        + [np.sqrt(2.0) * np.cos(2 * n * x) for n in range(1, n_modes)]
    )
    psi = coeff @ basis
    if psi[np.argmin(np.abs(x - np.pi / 2))] < 0:
        coeff = -coeff
        psi = -psi
    psi /= np.sqrt(np.mean(psi**2))
    return float(values[0]), psi, coeff


def fourier_state(
    x: NDArray[np.float64], coeff: NDArray[np.float64]
) -> tuple[NDArray[np.float64], NDArray[np.float64], float, NDArray[np.float64]]:
    """Evaluate a normalized finite cosine series and its Schrödinger residual."""
    order = len(coeff) - 1
    basis = np.vstack(
        [np.ones_like(x)]
        + [np.sqrt(2.0) * np.cos(2 * n * x) for n in range(1, order + 1)]
    )
    psi = coeff @ basis
    psi /= np.sqrt(np.mean(psi**2))
    kinetic = np.zeros_like(x)
    for n in range(1, order + 1):
        kinetic += (2.0 * n) ** 2 * coeff[n] * np.sqrt(2.0) * np.cos(2 * n * x)
    h_psi = kinetic + 5.0 * np.cos(2.0 * x) * psi
    energy = float(np.mean(psi * h_psi))
    residual = h_psi - energy * psi
    return psi, h_psi, energy, residual


def exponential_state(
    x: NDArray[np.float64], coeff: NDArray[np.float64]
) -> tuple[NDArray[np.float64], NDArray[np.float64], NDArray[np.float64]]:
    """Return normalized psi and analytic first two derivatives of log(psi)."""
    harmonics = np.arange(1, len(coeff) + 1, dtype=float)
    angles = 2.0 * harmonics[:, None] * x[None, :]
    log_shape = coeff @ np.cos(angles)
    # Subtracting max prevents overflow and cancels during normalization.
    raw = np.exp(log_shape - np.max(log_shape))
    psi = raw / np.sqrt(np.mean(raw**2))
    f_prime = (-2.0 * harmonics * coeff) @ np.sin(angles)
    f_second = (-((2.0 * harmonics) ** 2) * coeff) @ np.cos(angles)
    return psi, f_prime, f_second


def state_quantities(
    x: NDArray[np.float64], coeff: NDArray[np.float64]
) -> tuple[NDArray[np.float64], NDArray[np.float64], float, NDArray[np.float64]]:
    psi, f_prime, f_second = exponential_state(x, coeff)
    h_psi = psi * (-(f_second + f_prime**2) + 5.0 * np.cos(2.0 * x))
    energy = float(np.mean(psi * h_psi))
    residual = h_psi - energy * psi
    return psi, h_psi, energy, residual


def metrics(
    x: NDArray[np.float64],
    coeff: NDArray[np.float64],
    psi_ref: NDArray[np.float64],
    energy_ref: float,
) -> Metrics:
    psi, h_psi, energy, residual = state_quantities(x, coeff)
    difference = psi - psi_ref
    return Metrics(
        energy=energy,
        energy_error=energy - energy_ref,
        wave_rmse=float(np.sqrt(np.mean(difference**2))),
        wave_max_error=float(np.max(np.abs(difference))),
        pde_rms=float(np.sqrt(np.mean(residual**2))),
        pde_relative=float(np.linalg.norm(residual) / np.linalg.norm(h_psi)),
        min_psi=float(np.min(psi)),
    )


def initial_log_fit(
    x: NDArray[np.float64], psi_ref: NDArray[np.float64], order: int
) -> NDArray[np.float64]:
    design = np.column_stack([np.cos(2.0 * k * x) for k in range(1, order + 1)])
    centered_log = np.log(psi_ref) - np.mean(np.log(psi_ref))
    return np.linalg.lstsq(design, centered_log, rcond=None)[0]


def fit_formulation(
    x: NDArray[np.float64],
    psi_ref: NDArray[np.float64],
    order: int,
    formulation: str,
    initial: NDArray[np.float64],
) -> tuple[NDArray[np.float64], float, float]:
    """Fit coefficients; return coefficients, objective norm, Jacobian condition."""

    if formulation == "wave":

        def residual(c: NDArray[np.float64]) -> NDArray[np.float64]:
            return exponential_state(x, c)[0] - psi_ref

    elif formulation == "log":
        target = np.log(psi_ref) - np.mean(np.log(psi_ref))

        def residual(c: NDArray[np.float64]) -> NDArray[np.float64]:
            harmonics = np.arange(1, order + 1, dtype=float)
            return c @ np.cos(2.0 * harmonics[:, None] * x[None, :]) - target

    elif formulation == "pde":

        def residual(c: NDArray[np.float64]) -> NDArray[np.float64]:
            return state_quantities(x, c)[3]

    else:
        raise ValueError(f"Unknown formulation: {formulation}")

    fit = least_squares(
        residual,
        initial,
        bounds=(-4.0, 4.0),
        xtol=1e-13,
        ftol=1e-13,
        gtol=1e-13,
        max_nfev=3000,
    )
    singular_values = np.linalg.svd(fit.jac, compute_uv=False)
    condition = float(singular_values[0] / singular_values[-1])
    objective_rms = float(np.linalg.norm(fit.fun) / np.sqrt(fit.fun.size))
    return fit.x, objective_rms, condition


def fourier_truncation_metrics(
    x: NDArray[np.float64],
    psi_ref: NDArray[np.float64],
    energy_ref: float,
    order: int,
) -> dict[str, float]:
    """Evaluate an order-m cosine Galerkin baseline with m free ratios."""
    _, vector = eigh(hamiltonian_matrix(order + 1))
    coeff = vector[:, 0]
    basis = np.vstack(
        [np.ones_like(x)]
        + [np.sqrt(2.0) * np.cos(2 * n * x) for n in range(1, order + 1)]
    )
    psi = coeff @ basis
    if psi[np.argmin(np.abs(x - np.pi / 2))] < 0:
        coeff = -coeff
        psi = -psi
    # Differentiate the finite Fourier expansion analytically.
    h_psi = 5.0 * np.cos(2.0 * x) * psi
    for n in range(1, order + 1):
        h_psi += (2.0 * n) ** 2 * coeff[n] * np.sqrt(2.0) * np.cos(2 * n * x)
    energy = float(np.mean(psi * h_psi))
    residual = h_psi - energy * psi
    difference = psi - psi_ref
    return {
        "order": order,
        "energy": energy,
        "energy_error": energy - energy_ref,
        "wave_rmse": float(np.sqrt(np.mean(difference**2))),
        "wave_max_error": float(np.max(np.abs(difference))),
        "pde_rms": float(np.sqrt(np.mean(residual**2))),
        "pde_relative": float(np.linalg.norm(residual) / np.linalg.norm(h_psi)),
        "min_psi": float(np.min(psi)),
        "coefficients": coeff,
    }


def write_csv(path: Path, rows: list[dict[str, object]]) -> None:
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def plot_diagnostics(
    x: NDArray[np.float64],
    psi_ref: NDArray[np.float64],
    energy_ref: float,
    coeff: NDArray[np.float64],
) -> None:
    psi, _, energy, residual = fourier_state(x, coeff)
    formula = r"$\psi=c_0+\sqrt{2}\sum_{n=1}^{5}c_n\cos(2nx)$"
    parameter_parts = [f"c{i}={value:.9g}" for i, value in enumerate(coeff)]
    parameter_text = ", ".join(parameter_parts[:3]) + "\n" + ", ".join(
        parameter_parts[3:]
    )

    fig, axes = plt.subplots(2, 2, figsize=(11, 8.5))
    axes[0, 0].plot(x, psi_ref, label="spectral reference", lw=2)
    axes[0, 0].plot(x, psi, "--", label="ansatz", lw=1.5)
    axes[0, 0].set(xlabel="x", ylabel=r"$\psi(x)$", title="Ground state")
    axes[0, 0].legend()

    axes[0, 1].plot(x, psi - psi_ref)
    axes[0, 1].axhline(0, color="black", lw=0.7)
    axes[0, 1].set(xlabel="x", ylabel="ansatz - reference", title="Wavefunction error")

    axes[1, 0].plot(x, residual)
    axes[1, 0].axhline(0, color="black", lw=0.7)
    axes[1, 0].set(xlabel="x", ylabel=r"$H\psi-E\psi$", title="PDE residual")

    axes[1, 1].scatter(psi_ref[::8], psi[::8], s=8, alpha=0.6)
    lower = min(float(np.min(psi_ref)), float(np.min(psi)))
    upper = max(float(np.max(psi_ref)), float(np.max(psi)))
    axes[1, 1].plot([lower, upper], [lower, upper], color="black", lw=1)
    axes[1, 1].set(
        xlabel="reference psi",
        ylabel="ansatz psi",
        title="Parity plot",
        aspect="equal",
    )
    fig.suptitle(
        f"{formula}\n{parameter_text}\n"
        f"E={energy:.10f}, reference E={energy_ref:.10f}",
        fontsize=9,
    )
    fig.tight_layout(rect=(0, 0, 1, 0.88))
    fig.savefig(OUT / "final_diagnostics.png", dpi=180)
    plt.close(fig)


def main() -> None:
    x = 2.0 * np.pi * np.arange(GRID_SIZE) / GRID_SIZE
    energy_ref, psi_ref, _ = reference_solution(x)
    scipy_value = float(mathieu_a(0, 2.5))

    convergence_rows: list[dict[str, object]] = []
    for n_modes in [4, 6, 8, 12, 20, 40, 80]:
        value = float(eigh(hamiltonian_matrix(n_modes))[0][0])
        convergence_rows.append(
            {
                "modes": n_modes,
                "eigenvalue": f"{value:.16g}",
                "abs_error_vs_mathieu_a": f"{abs(value - scipy_value):.6e}",
            }
        )
    write_csv(OUT / "reference_convergence.csv", convergence_rows)

    result_rows: list[dict[str, object]] = []
    fits: dict[tuple[int, str], NDArray[np.float64]] = {}
    for order in [1, 2, 3]:
        log_initial = initial_log_fit(x, psi_ref, order)
        starts = {
            "wave": log_initial,
            "log": np.zeros(order),
            "pde": log_initial,
        }
        for formulation in ["wave", "log", "pde"]:
            coeff, objective_rms, condition = fit_formulation(
                x, psi_ref, order, formulation, starts[formulation]
            )
            fits[(order, formulation)] = coeff
            score = metrics(x, coeff, psi_ref, energy_ref)
            result_rows.append(
                {
                    "family": "exponential",
                    "order": order,
                    "formulation": formulation,
                    "coefficients": ";".join(f"{value:.12g}" for value in coeff),
                    "objective_rms": f"{objective_rms:.8e}",
                    "jacobian_condition": f"{condition:.8e}",
                    "energy": f"{score.energy:.14g}",
                    "energy_error": f"{score.energy_error:.8e}",
                    "wave_rmse": f"{score.wave_rmse:.8e}",
                    "wave_max_error": f"{score.wave_max_error:.8e}",
                    "pde_rms": f"{score.pde_rms:.8e}",
                    "pde_relative": f"{score.pde_relative:.8e}",
                    "min_psi": f"{score.min_psi:.8e}",
                }
            )
    write_csv(OUT / "fit_comparison.csv", result_rows)

    baseline_rows: list[dict[str, object]] = []
    for order in [1, 2, 3, 4, 5]:
        baseline = fourier_truncation_metrics(x, psi_ref, energy_ref, order)
        baseline_rows.append(
            {
                key: (
                    ";".join(f"{v:.12g}" for v in value)
                    if key == "coefficients"
                    else f"{value:.12g}"
                    if isinstance(value, float)
                    else value
                )
                for key, value in baseline.items()
            }
        )
    write_csv(OUT / "fourier_baseline.csv", baseline_rows)

    # Robustness of the nonlinear third-order PDE fit to starts and grid density.
    nonlinear_selected = fits[(3, "pde")]
    robustness_rows: list[dict[str, object]] = []
    rng = np.random.default_rng(SEED)
    for trial in range(12):
        start = nonlinear_selected + rng.normal(scale=0.25, size=3)
        coeff, objective_rms, condition = fit_formulation(x, psi_ref, 3, "pde", start)
        robustness_rows.append(
            {
                "case": f"perturbed_start_{trial:02d}",
                "grid_size": GRID_SIZE,
                "coefficients": ";".join(f"{value:.12g}" for value in coeff),
                "coefficient_distance": f"{np.linalg.norm(coeff - nonlinear_selected):.8e}",
                "objective_rms": f"{objective_rms:.8e}",
                "jacobian_condition": f"{condition:.8e}",
            }
        )
    for reduced_size in [1024, 2048, 4096]:
        reduced_x = 2.0 * np.pi * np.arange(reduced_size) / reduced_size
        _, reduced_ref, _ = reference_solution(reduced_x)
        coeff, objective_rms, condition = fit_formulation(
            reduced_x, reduced_ref, 3, "pde", nonlinear_selected
        )
        robustness_rows.append(
            {
                "case": "reduced_grid",
                "grid_size": reduced_size,
                "coefficients": ";".join(f"{value:.12g}" for value in coeff),
                "coefficient_distance": f"{np.linalg.norm(coeff - nonlinear_selected):.8e}",
                "objective_rms": f"{objective_rms:.8e}",
                "jacobian_condition": f"{condition:.8e}",
            }
        )
    write_csv(OUT / "robustness.csv", robustness_rows)

    # Final five-harmonic cosine ansatz (six normalized coefficients, five ratios).
    _, final_vectors = eigh(hamiltonian_matrix(6))
    selected = final_vectors[:, 0]
    final_psi = fourier_state(x, selected)[0]
    if final_psi[np.argmin(np.abs(x - np.pi / 2))] < 0:
        selected = -selected
        final_psi = -final_psi
    plot_diagnostics(x, psi_ref, energy_ref, selected)

    # A compact machine-readable summary for documentation and tests.
    _, final_h_psi, final_energy, final_residual = fourier_state(x, selected)
    difference = final_psi - psi_ref
    final_metrics = {
        "energy": final_energy,
        "energy_error": final_energy - energy_ref,
        "wave_rmse": float(np.sqrt(np.mean(difference**2))),
        "wave_max_error": float(np.max(np.abs(difference))),
        "pde_rms": float(np.sqrt(np.mean(final_residual**2))),
        "pde_relative": float(
            np.linalg.norm(final_residual) / np.linalg.norm(final_h_psi)
        ),
        "min_psi": float(np.min(final_psi)),
    }
    summary_rows = [
        {"quantity": "reference_energy", "value": f"{energy_ref:.16g}"},
        {"quantity": "scipy_mathieu_a", "value": f"{scipy_value:.16g}"},
        *[
            {"quantity": f"c{i}", "value": f"{value:.16g}"}
            for i, value in enumerate(selected)
        ],
        *[
            {"quantity": key, "value": f"{value:.16g}"}
            for key, value in final_metrics.items()
        ],
    ]
    write_csv(OUT / "final_summary.csv", summary_rows)

    print(f"Reference lambda: {energy_ref:.15f}")
    print(f"scipy.mathieu_a: {scipy_value:.15f}")
    print("Selected Fourier coefficients:", " ".join(f"{v:.12g}" for v in selected))
    print(final_metrics)


if __name__ == "__main__":
    main()
