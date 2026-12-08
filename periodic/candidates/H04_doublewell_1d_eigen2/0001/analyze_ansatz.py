"""Reproducible spectral analysis for the second periodic Mathieu eigenpair."""

from __future__ import annotations

import csv
from dataclasses import dataclass
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from numpy.typing import NDArray
from scipy.linalg import eigh
from scipy.optimize import least_squares
from scipy.special import mathieu_a, mathieu_b

OUT = Path(__file__).resolve().parent
AMPLITUDE = 5.0
Q = AMPLITUDE / 2.0
REFERENCE_SIZE = 60


@dataclass(frozen=True)
class Fit:
    method: str
    size: int
    eigenvalue: float
    coefficients: NDArray[np.float64]


def odd_matrix(size: int) -> tuple[NDArray[np.float64], NDArray[np.int64]]:
    """Return the operator matrix in sin(x), sin(3x), ... sin((2K-1)x)."""
    modes = 2 * np.arange(size) + 1
    matrix = np.diag(modes.astype(float) ** 2)
    matrix[0, 0] -= Q
    indices = np.arange(size - 1)
    matrix[indices, indices + 1] = Q
    matrix[indices + 1, indices] = Q
    return matrix, modes


def orient_and_normalize(coefficients: NDArray[np.float64]) -> NDArray[np.float64]:
    coefficients = np.asarray(coefficients, dtype=float)
    coefficients = coefficients * (np.sqrt(2.0) / np.linalg.norm(coefficients))
    return coefficients if coefficients[0] >= 0 else -coefficients


def galerkin_fit(size: int) -> Fit:
    matrix, _ = odd_matrix(size)
    values, vectors = eigh(matrix)
    coefficients = orient_and_normalize(vectors[:, 0])
    return Fit("Galerkin", size, float(values[0]), coefficients)


def projected_fit(size: int, reference: Fit) -> Fit:
    coefficients = orient_and_normalize(reference.coefficients[:size])
    matrix, _ = odd_matrix(size)
    eigenvalue = float(coefficients @ matrix @ coefficients / 2.0)
    return Fit("L2 projection", size, eigenvalue, coefficients)


def collocation_fit(size: int, initial: Fit, point_count: int = 4096) -> Fit:
    """Minimize the strong-form residual with normalization imposed exactly."""
    x = (np.arange(point_count) + 0.5) * (2.0 * np.pi / point_count)
    _, modes = odd_matrix(size)
    basis = np.sin(np.outer(x, modes))
    second_derivative_factor = modes.astype(float) ** 2

    def unpack(parameters: NDArray[np.float64]) -> tuple[float, NDArray[np.float64]]:
        raw = np.r_[1.0, parameters[:-1]]
        return float(parameters[-1]), orient_and_normalize(raw)

    def residual(parameters: NDArray[np.float64]) -> NDArray[np.float64]:
        eigenvalue, coefficients = unpack(parameters)
        kinetic = basis @ (second_derivative_factor * coefficients)
        psi = basis @ coefficients
        return (
            kinetic + AMPLITUDE * np.cos(2.0 * x) * psi - eigenvalue * psi
        ) / np.sqrt(point_count)

    ratios = initial.coefficients[1:] / initial.coefficients[0]
    result = least_squares(
        residual,
        np.r_[ratios, initial.eigenvalue],
        xtol=1e-14,
        ftol=1e-14,
        gtol=1e-14,
        max_nfev=3000,
    )
    eigenvalue, coefficients = unpack(result.x)
    if not result.success:
        raise RuntimeError(result.message)
    return Fit("Strong-residual LS", size, eigenvalue, coefficients)


def pad(coefficients: NDArray[np.float64], size: int) -> NDArray[np.float64]:
    result = np.zeros(size)
    result[: len(coefficients)] = coefficients
    return result


def metrics(fit: Fit, reference: Fit) -> dict[str, float | str | int]:
    ref = reference.coefficients
    coefficient_error = pad(fit.coefficients, len(ref)) - ref
    operator, _ = odd_matrix(len(ref))
    residual_coefficients = operator @ pad(
        fit.coefficients, len(ref)
    ) - fit.eigenvalue * pad(fit.coefficients, len(ref))
    x = np.linspace(0.0, 2.0 * np.pi, 20001)
    point_error = evaluate_series(fit, x) - evaluate_series(reference, x)
    return {
        "method": fit.method,
        "harmonics": fit.size,
        "lambda": fit.eigenvalue,
        "lambda_abs_error": abs(fit.eigenvalue - reference.eigenvalue),
        "psi_relative_L2_error": np.linalg.norm(coefficient_error)
        / np.linalg.norm(ref),
        "psi_max_abs_error": np.max(np.abs(point_error)),
        "residual_L2_over_psi_L2": np.linalg.norm(residual_coefficients)
        / np.linalg.norm(fit.coefficients),
        "normalization_error": abs(
            np.pi * fit.coefficients @ fit.coefficients - 2.0 * np.pi
        ),
    }


def evaluate_series(fit: Fit, x: NDArray[np.float64]) -> NDArray[np.float64]:
    modes = 2 * np.arange(fit.size) + 1
    return np.sin(np.outer(x, modes)) @ fit.coefficients


def save_plots(reference: Fit, selected: Fit, candidates: list[Fit]) -> None:
    x = np.linspace(0.0, 2.0 * np.pi, 2001)
    reference_values = evaluate_series(reference, x)
    selected_values = evaluate_series(selected, x)

    figure, axes = plt.subplots(2, 1, figsize=(8.5, 7.0), sharex=True)
    axes[0].plot(x, reference_values, "k-", linewidth=2, label="60-mode reference")
    axes[0].plot(
        x,
        selected_values,
        "--",
        linewidth=1.7,
        label=f"{selected.size}-harmonic ansatz",
    )
    axes[0].set_ylabel(r"$\psi(x)$")
    axes[0].legend()
    title_terms = [
        f"({coefficient:+.8g}) sin({mode}x)"
        for coefficient, mode in zip(
            selected.coefficients, 2 * np.arange(selected.size) + 1
        )
    ]
    axes[0].set_title(
        "Selected ansatz:\n"
        + " + ".join(title_terms[:3])
        + "\n"
        + " + ".join(title_terms[3:])
        + f";  $\\lambda={selected.eigenvalue:.12g}$"
    )
    axes[1].plot(x, selected_values - reference_values, color="tab:red")
    axes[1].set_xlabel(r"$x$")
    axes[1].set_ylabel("ansatz - reference")
    axes[1].grid(alpha=0.25)
    figure.tight_layout()
    figure.savefig(OUT / "selected_ansatz_diagnostics.png", dpi=180)
    plt.close(figure)

    figure, axes = plt.subplots(2, 1, figsize=(8.0, 6.5), sharex=True)
    operator, _ = odd_matrix(REFERENCE_SIZE)
    for fit in candidates:
        coeff = pad(fit.coefficients, REFERENCE_SIZE)
        residual_coeff = operator @ coeff - fit.eigenvalue * coeff
        residual_fit = Fit("residual", REFERENCE_SIZE, 0.0, residual_coeff)
        axes[0].plot(
            x, evaluate_series(fit, x) - reference_values, label=f"K={fit.size}"
        )
        axes[1].plot(x, evaluate_series(residual_fit, x), label=f"K={fit.size}")
    axes[0].set_ylabel("eigenfunction error")
    axes[1].set_ylabel(r"$(-\psi''+V\psi)-\lambda\psi$")
    axes[1].set_xlabel(r"$x$")
    for axis in axes:
        axis.grid(alpha=0.25)
        axis.legend(ncol=2)
    figure.tight_layout()
    figure.savefig(OUT / "truncation_residuals.png", dpi=180)
    plt.close(figure)


def main() -> None:
    reference = galerkin_fit(REFERENCE_SIZE)
    scipy_value = float(mathieu_b(1, Q))
    if abs(reference.eigenvalue - scipy_value) > 1e-12:
        raise AssertionError(
            "Spectral reference disagrees with scipy.special.mathieu_b"
        )

    rows: list[dict[str, float | str | int]] = []
    galerkin_candidates: list[Fit] = []
    for size in (1, 2, 3, 4, 5, 6):
        galerkin = galerkin_fit(size)
        projection = projected_fit(size, reference)
        collocation = collocation_fit(size, galerkin)
        galerkin_candidates.append(galerkin)
        rows.extend(
            metrics(fit, reference) for fit in (galerkin, projection, collocation)
        )

    with (OUT / "fit_comparison.csv").open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)

    selected = galerkin_candidates[4]
    save_plots(
        reference,
        selected,
        [galerkin_candidates[index] for index in (0, 1, 2, 3, 4)],
    )

    with (OUT / "fit_summary.txt").open("w", encoding="utf-8") as handle:
        handle.write(f"reference lambda = {reference.eigenvalue:.16g}\n")
        handle.write(f"scipy mathieu_b(1, 2.5) = {scipy_value:.16g}\n")
        handle.write(
            "reference first 10 coefficients = "
            + np.array2string(reference.coefficients[:10], precision=16)
            + "\n"
        )
        handle.write(f"selected lambda = {selected.eigenvalue:.16g}\n")
        handle.write(
            "selected coefficients = "
            + np.array2string(selected.coefficients, precision=16)
            + "\n"
        )
        handle.write(
            "selected coefficient ratios = "
            + np.array2string(
                selected.coefficients / selected.coefficients[0], precision=16
            )
            + "\n"
        )
        handle.write("selected metrics = " + repr(metrics(selected, reference)) + "\n")
        handle.write("lowest periodic characteristic values =\n")
        characteristic_values = sorted(
            [("a0", float(mathieu_a(0, Q)))]
            + [(f"a{order}", float(mathieu_a(order, Q))) for order in range(1, 5)]
            + [(f"b{order}", float(mathieu_b(order, Q))) for order in range(1, 5)],
            key=lambda pair: pair[1],
        )
        for name, value in characteristic_values:
            handle.write(f"  {name}: {value:.16g}\n")

        handle.write("collocation point-count sensitivity for K=5 =\n")
        for point_count in (512, 2048, 8192):
            sensitivity_fit = collocation_fit(5, galerkin_candidates[4], point_count)
            handle.write(
                f"  N={point_count}: lambda={sensitivity_fit.eigenvalue:.16g}, "
                f"coefficients={np.array2string(sensitivity_fit.coefficients, precision=12)}\n"
            )

        handle.write("reference-size sensitivity =\n")
        for size in (20, 40, 60):
            sensitivity_reference = galerkin_fit(size)
            handle.write(
                f"  K={size}: lambda={sensitivity_reference.eigenvalue:.16g}\n"
            )

    # Independent numerical identities guard the symmetry sector and normalization.
    assert (
        abs(np.pi * selected.coefficients @ selected.coefficients - 2.0 * np.pi) < 1e-13
    )
    assert (
        np.max(
            np.abs(
                evaluate_series(selected, x := np.linspace(0, np.pi, 101))
                + evaluate_series(selected, x + np.pi)
            )
        )
        < 1e-13
    )
    assert abs(selected.eigenvalue - reference.eigenvalue) < 5e-11


if __name__ == "__main__":
    main()
