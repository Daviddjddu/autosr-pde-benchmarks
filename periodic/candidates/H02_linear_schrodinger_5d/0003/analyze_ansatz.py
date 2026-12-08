"""Evaluate progressively refined ansatzes for the separable 5D eigenproblem.

The independent reference is a cosine-Fourier Galerkin discretization of each
one-dimensional operator.  All integrals use the normalized inner product
mean(f*g) on [0, 2*pi].
"""

from __future__ import annotations

import csv
from dataclasses import dataclass
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from numpy.typing import NDArray
from scipy.linalg import eigh
from scipy.optimize import least_squares, minimize
from scipy.special import mathieu_a

AMPLITUDES = np.array(
    [
        0.162944737278636,
        0.181158387415124,
        0.025397363258701,
        0.182675171227804,
        0.126471849245082,
    ]
)
OUTDIR = Path(__file__).resolve().parent


@dataclass
class Reference1D:
    amplitude: float
    eigenvalue: float
    x: NDArray[np.float64]
    u: NDArray[np.float64]


def spectral_reference(
    amplitude: float, modes: int = 48, points: int = 16384
) -> Reference1D:
    """Return the normalized positive ground state from a cosine Galerkin solve."""
    hamiltonian = np.diag(np.arange(modes, dtype=float) ** 2)
    hamiltonian[0, 1] = hamiltonian[1, 0] = amplitude / np.sqrt(2.0)
    for index in range(1, modes - 1):
        hamiltonian[index, index + 1] = amplitude / 2.0
        hamiltonian[index + 1, index] = amplitude / 2.0
    eigenvalues, eigenvectors = eigh(hamiltonian, subset_by_index=[0, 0])
    coefficients = eigenvectors[:, 0]
    if coefficients[0] < 0:
        coefficients *= -1
    x = 2.0 * np.pi * np.arange(points) / points
    u = np.full(points, coefficients[0])
    for mode in range(1, modes):
        u += np.sqrt(2.0) * coefficients[mode] * np.cos(mode * x)
    u /= np.sqrt(np.mean(u**2))
    return Reference1D(amplitude, float(eigenvalues[0]), x, u)


def exponential_state(
    x: NDArray[np.float64], coefficients: NDArray[np.float64]
) -> NDArray[np.float64]:
    """Normalized positive state exp(sum_k b_k cos(k*x))."""
    exponent = np.zeros_like(x)
    for harmonic, coefficient in enumerate(coefficients, start=1):
        exponent += coefficient * np.cos(harmonic * x)
    exponent -= np.max(exponent)
    state = np.exp(exponent)
    return state / np.sqrt(np.mean(state**2))


def derivatives(
    x: NDArray[np.float64], coefficients: NDArray[np.float64]
) -> tuple[NDArray[np.float64], NDArray[np.float64]]:
    """First and second derivatives of the exponent."""
    first = np.zeros_like(x)
    second = np.zeros_like(x)
    for harmonic, coefficient in enumerate(coefficients, start=1):
        first -= harmonic * coefficient * np.sin(harmonic * x)
        second -= harmonic**2 * coefficient * np.cos(harmonic * x)
    return first, second


def local_operator(
    amplitude: float, x: NDArray[np.float64], coefficients: NDArray[np.float64]
) -> tuple[NDArray[np.float64], NDArray[np.float64], float]:
    """Return u, H*u, and its Rayleigh quotient for an exponential state."""
    state = exponential_state(x, coefficients)
    first, second = derivatives(x, coefficients)
    hu = state * (-(second + first**2) + amplitude * np.cos(x))
    energy = float(np.mean(state * hu))
    return state, hu, energy


def coefficients_log_fit(reference: Reference1D, harmonics: int) -> NDArray[np.float64]:
    """Fit log(u), the natural linear fitting formulation for this ansatz."""
    design = np.column_stack(
        [np.ones(reference.x.size)]
        + [np.cos(k * reference.x) for k in range(1, harmonics + 1)]
    )
    fit, *_ = np.linalg.lstsq(design, np.log(reference.u), rcond=None)
    return fit[1:]


def coefficients_wave_fit(
    reference: Reference1D, harmonics: int
) -> NDArray[np.float64]:
    """Fit the normalized wavefunction directly in relative residuals."""
    start = coefficients_log_fit(reference, harmonics)

    def residual(coefficients: NDArray[np.float64]) -> NDArray[np.float64]:
        return exponential_state(reference.x, coefficients) / reference.u - 1.0

    return least_squares(residual, start, xtol=1e-14, ftol=1e-14, gtol=1e-14).x


def coefficients_residual_fit(
    reference: Reference1D, harmonics: int
) -> NDArray[np.float64]:
    """Minimize the eigen-equation residual, including its optimal eigenvalue."""
    start = coefficients_log_fit(reference, harmonics)

    def objective(coefficients: NDArray[np.float64]) -> float:
        _, hu, energy = local_operator(reference.amplitude, reference.x, coefficients)
        state = exponential_state(reference.x, coefficients)
        return float(np.mean((hu - energy * state) ** 2))

    result = minimize(
        objective, start, method="BFGS", options={"gtol": 1e-12, "maxiter": 2000}
    )
    # BFGS can report precision loss after already converging to machine-level changes.
    if not np.all(np.isfinite(result.x)):
        raise RuntimeError(f"Residual fit failed: {result.message}")
    return result.x


def metrics(
    reference: Reference1D, coefficients: NDArray[np.float64]
) -> dict[str, float]:
    state, hu, energy = local_operator(reference.amplitude, reference.x, coefficients)
    residual = hu - energy * state
    overlap = float(np.mean(state * reference.u))
    return {
        "energy": energy,
        "energy_abs_error": abs(energy - reference.eigenvalue),
        "wave_rel_l2": float(
            np.sqrt(np.mean(((state - reference.u) / reference.u) ** 2))
        ),
        "wave_max_rel": float(np.max(np.abs(state / reference.u - 1.0))),
        "ratio_min": float(np.min(state / reference.u)),
        "ratio_max": float(np.max(state / reference.u)),
        "residual_l2": float(np.sqrt(np.mean(residual**2))),
        "infidelity": max(0.0, 1.0 - overlap**2),
    }


def main() -> None:
    references = [spectral_reference(amplitude) for amplitude in AMPLITUDES]
    rows: list[dict[str, float | int | str]] = []
    coefficient_rows: list[dict[str, float | int | str]] = []

    # Iteration 1: parameter-free first-order perturbative exponential.
    # Iteration 2: one harmonic, using three distinct fitting objectives.
    # Iteration 3: three harmonics, again testing all fitting formulations.
    for coordinate, reference in enumerate(references, start=1):
        candidates: list[tuple[str, int, NDArray[np.float64]]] = [
            ("iteration_1_perturbative", 1, np.array([-reference.amplitude])),
            ("iteration_2_log_fit", 1, coefficients_log_fit(reference, 1)),
            ("iteration_2_wave_fit", 1, coefficients_wave_fit(reference, 1)),
            ("iteration_2_residual_fit", 1, coefficients_residual_fit(reference, 1)),
            ("iteration_3_log_fit", 3, coefficients_log_fit(reference, 3)),
            ("iteration_3_wave_fit", 3, coefficients_wave_fit(reference, 3)),
            ("iteration_3_residual_fit", 3, coefficients_residual_fit(reference, 3)),
        ]
        for method, harmonics, coefficients in candidates:
            row: dict[str, float | int | str] = {
                "method": method,
                "coordinate": coordinate,
                "amplitude": reference.amplitude,
                "harmonics": harmonics,
            }
            row.update(metrics(reference, coefficients))
            rows.append(row)
            coefficient_row: dict[str, float | int | str] = {
                "method": method,
                "coordinate": coordinate,
                "amplitude": reference.amplitude,
            }
            for index, value in enumerate(coefficients, start=1):
                coefficient_row[f"b{index}"] = float(value)
            coefficient_rows.append(coefficient_row)

    with (OUTDIR / "iteration_metrics.csv").open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    all_fields = ["method", "coordinate", "amplitude", "b1", "b2", "b3"]
    with (OUTDIR / "fitted_coefficients.csv").open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=all_fields, extrasaction="ignore")
        writer.writeheader()
        for row in coefficient_rows:
            writer.writerow(row)

    one_d_values = np.array([reference.eigenvalue for reference in references])
    characteristic_values = np.array(
        [mathieu_a(0, 2.0 * value) / 4.0 for value in AMPLITUDES]
    )
    summary = np.column_stack(
        (np.arange(1, 6), AMPLITUDES, one_d_values, characteristic_values)
    )
    np.savetxt(
        OUTDIR / "reference_eigenvalues.csv",
        summary,
        delimiter=",",
        header="coordinate,amplitude,spectral_mu,mathieu_mu",
        comments="",
        fmt=["%d", "%.15g", "%.16g", "%.16g"],
    )

    methods = list(dict.fromkeys(str(row["method"]) for row in rows))
    aggregate_rows: list[dict[str, float | str]] = []
    for method in methods:
        selected = [row for row in rows if row["method"] == method]
        overlap_squared = np.prod([1.0 - float(row["infidelity"]) for row in selected])
        ratio_min = np.prod([float(row["ratio_min"]) for row in selected])
        ratio_max = np.prod([float(row["ratio_max"]) for row in selected])
        aggregate_rows.append(
            {
                "method": method,
                "energy_abs_error": sum(
                    float(row["energy_abs_error"]) for row in selected
                ),
                "wave_max_rel": max(1.0 - ratio_min, ratio_max - 1.0),
                "residual_l2": float(
                    np.sqrt(sum(float(row["residual_l2"]) ** 2 for row in selected))
                ),
                "infidelity": 1.0 - overlap_squared,
            }
        )
    with (OUTDIR / "aggregate_5d_metrics.csv").open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(aggregate_rows[0]))
        writer.writeheader()
        writer.writerows(aggregate_rows)

    convergence_rows = []
    exact_total = float(characteristic_values.sum())
    for modes in (4, 6, 8, 12, 20, 32, 48):
        estimate = sum(
            spectral_reference(value, modes=modes, points=1024).eigenvalue
            for value in AMPLITUDES
        )
        convergence_rows.append(
            {
                "modes_per_coordinate": modes,
                "eigenvalue": estimate,
                "absolute_error": abs(estimate - exact_total),
            }
        )
    with (OUTDIR / "spectral_convergence.csv").open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(convergence_rows[0]))
        writer.writeheader()
        writer.writerows(convergence_rows)
    figure, axes = plt.subplots(1, 3, figsize=(13.5, 4.2))
    labels = {
        "iteration_1_perturbative": "I1 perturbative K=1",
        "iteration_2_log_fit": "I2 log fit K=1",
        "iteration_2_wave_fit": "I2 wave fit K=1",
        "iteration_2_residual_fit": "I2 residual fit K=1",
        "iteration_3_log_fit": "I3 log fit K=3",
        "iteration_3_wave_fit": "I3 wave fit K=3",
        "iteration_3_residual_fit": "I3 residual fit K=3",
    }
    for method in methods:
        selected = [row for row in rows if row["method"] == method]
        x_values = [float(row["amplitude"]) for row in selected]
        axes[0].plot(
            x_values,
            [float(row["energy_abs_error"]) for row in selected],
            "o-",
            label=labels[method],
        )
        axes[1].plot(x_values, [float(row["wave_max_rel"]) for row in selected], "o-")
        axes[2].plot(x_values, [float(row["residual_l2"]) for row in selected], "o-")
    for axis, title, ylabel in zip(
        axes,
        ["Energy accuracy", "Wavefunction accuracy", "PDE residual"],
        [r"$|E-\mu_0|$", "maximum relative error", r"$\|(H-E)u\|_2$"],
        strict=True,
    ):
        axis.set_yscale("log")
        axis.set_xlabel("potential amplitude a")
        axis.set_ylabel(ylabel)
        axis.set_title(title)
        axis.grid(alpha=0.25)
    axes[0].legend(fontsize=7)
    figure.suptitle(r"Ansatz $u=Z^{-1/2}\exp[\sum_{k=1}^K b_k\cos(kx)]$")
    figure.tight_layout()
    figure.savefig(OUTDIR / "ansatz_iterations.png", dpi=180)
    plt.close(figure)

    # Residual shape for the worst (largest-amplitude) coordinate.
    reference = references[int(np.argmax(AMPLITUDES))]
    figure, axis = plt.subplots(figsize=(7.2, 4.2))
    for method, coefficients in [
        ("I1 perturbative K=1", np.array([-reference.amplitude])),
        ("I2 residual fit K=1", coefficients_residual_fit(reference, 1)),
        ("I3 residual fit K=3", coefficients_residual_fit(reference, 3)),
    ]:
        state, hu, energy = local_operator(
            reference.amplitude, reference.x, coefficients
        )
        axis.plot(reference.x, hu - energy * state, label=method)
    axis.set_xlabel("x")
    axis.set_ylabel(r"$(H-E)u$")
    axis.set_title(
        f"Residual profiles at largest amplitude a={reference.amplitude:.6f}"
    )
    axis.grid(alpha=0.25)
    axis.legend()
    figure.tight_layout()
    figure.savefig(OUTDIR / "worst_case_residual.png", dpi=180)
    plt.close(figure)

    print(f"5D spectral eigenvalue: {one_d_values.sum():.16g}")
    print(f"5D Mathieu eigenvalue:  {characteristic_values.sum():.16g}")
    print(
        f"spectral/Mathieu difference: {abs(one_d_values.sum() - characteristic_values.sum()):.3e}"
    )
    for method in methods:
        selected = [row for row in rows if row["method"] == method]
        print(
            f"{method:28s} max energy error={max(float(row['energy_abs_error']) for row in selected):.3e} "
            f"max wave rel={max(float(row['wave_max_rel']) for row in selected):.3e} "
            f"max residual={max(float(row['residual_l2']) for row in selected):.3e}"
        )


if __name__ == "__main__":
    main()
