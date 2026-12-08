"""Reproducible analysis for the 10D separable periodic eigenproblem.

The 10D ground state is a product of 1D ground states.  This script compares
three increasingly accurate product ansatzes and saves the final Fourier
coefficients and diagnostic plots.  All integrals use the normalized 1D mean
<f> = (2*pi)^-1 integral_0^(2*pi) f(x) dx.
"""

import csv
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from scipy.linalg import eigh
from scipy.special import mathieu_a

OUT = Path(__file__).resolve().parent
A = np.array(
    [
        0.162944737278636,
        0.181158387415124,
        0.025397363258701,
        0.182675171227804,
        0.126471849245082,
        0.019508080999882,
        0.055699643773410,
        0.109376303840997,
        0.191501367086860,
        0.192977707039855,
    ],
    dtype=float,
)
N_FOURIER = 12
GRID_POINTS = 8192


def hamiltonian(a: float, n_fourier: int) -> np.ndarray:
    """Matrix of -d_xx + a cos(x) in {1,sqrt(2)cos(x),...} basis."""
    h = np.diag(np.arange(n_fourier + 1, dtype=float) ** 2)
    if n_fourier == 0:
        return h
    h[0, 1] = h[1, 0] = a / np.sqrt(2.0)
    for n in range(1, n_fourier):
        h[n, n + 1] = h[n + 1, n] = a / 2.0
    return h


def normalize(coefficients: np.ndarray) -> np.ndarray:
    return coefficients / np.linalg.norm(coefficients)


def evaluate(coefficients: np.ndarray, x: np.ndarray, derivative: int = 0) -> np.ndarray:
    """Evaluate a normalized real cosine series or its x-derivative."""
    value = np.full_like(x, coefficients[0] if derivative == 0 else 0.0, dtype=float)
    n = np.arange(1, len(coefficients), dtype=float)
    if derivative == 0:
        value += np.sqrt(2.0) * np.sum(coefficients[1:, None] * np.cos(n[:, None] * x), axis=0)
    elif derivative == 2:
        value += np.sqrt(2.0) * np.sum(
            -n[:, None] ** 2 * coefficients[1:, None] * np.cos(n[:, None] * x), axis=0
        )
    else:
        raise ValueError("only derivatives 0 and 2 are used")
    return value


def rayleigh_and_residual(a: float, coefficients: np.ndarray, x: np.ndarray) -> tuple[float, float]:
    """Return 1D Rayleigh quotient and L2 residual after its projection out."""
    h = hamiltonian(a, len(coefficients) - 1)
    energy = float(coefficients @ h @ coefficients)
    phi = evaluate(coefficients, x)
    second = evaluate(coefficients, x, derivative=2)
    residual = -second + a * np.cos(x) * phi - energy * phi
    return energy, float(np.sqrt(np.mean(residual**2)))


def candidate_coefficients(a: float, kind: str) -> np.ndarray:
    if kind == "constant":
        return np.array([1.0])
    if kind == "first_order":
        # 1 - a cos(x), written in the orthonormal cosine basis.
        return normalize(np.array([1.0, -a / np.sqrt(2.0)]))
    if kind == "third_order":
        # Rayleigh-Schrodinger series through O(a^3), followed by normalization.
        return normalize(
            np.array(
                [
                    1.0,
                    (-a + 7.0 * a**3 / 16.0) / np.sqrt(2.0),
                    (a**2 / 8.0) / np.sqrt(2.0),
                    (-a**3 / 144.0) / np.sqrt(2.0),
                ]
            )
        )
    if kind == "fourier_ground":
        return fourier_ground_coefficients(a, N_FOURIER)
    raise ValueError(f"unknown candidate: {kind}")


def fourier_ground_coefficients(a: float, n_fourier: int) -> np.ndarray:
    """Ground-state cosine coefficients with a specified spectral cutoff."""
    _eigenvalues, eigenvectors = eigh(hamiltonian(a, n_fourier))
    coefficients = eigenvectors[:, 0]
    # Fix the arbitrary eigensolver sign, choosing a positive mean value.
    return coefficients if coefficients[0] > 0.0 else -coefficients


def tensor_product_metrics(kind: str, x: np.ndarray) -> tuple[float, float, list[float], list[float]]:
    energies: list[float] = []
    residuals: list[float] = []
    for a in A:
        energy, residual = rayleigh_and_residual(a, candidate_coefficients(a, kind), x)
        energies.append(energy)
        residuals.append(residual)
    # Per-coordinate residuals are orthogonal to their factors at the Rayleigh energy,
    # so the normalized 10D residual norm is sqrt(sum_i ||r_i||^2).
    return float(sum(energies)), float(np.linalg.norm(residuals)), energies, residuals


def write_csv(rows: list[dict[str, float | str]], path: Path) -> None:
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def main() -> None:
    x = np.linspace(0.0, 2.0 * np.pi, GRID_POINTS, endpoint=False)
    candidates = ["constant", "first_order", "third_order", "fourier_ground"]
    rows: list[dict[str, float | str]] = []
    all_residuals: dict[str, list[float]] = {}
    for kind in candidates:
        energy, residual, _energies, residuals = tensor_product_metrics(kind, x)
        all_residuals[kind] = residuals
        rows.append(
            {
                "candidate": kind,
                "lambda_rayleigh": energy,
                "relative_lambda_error_vs_fourier": np.nan,
                "normalized_10d_residual_l2": residual,
                "max_1d_residual_l2": max(residuals),
            }
        )
    reference = float(rows[-1]["lambda_rayleigh"])
    for row in rows:
        row["relative_lambda_error_vs_fourier"] = abs(float(row["lambda_rayleigh"]) - reference) / abs(reference)
    write_csv(rows, OUT / "candidate_metrics.csv")

    coefficient_rows: list[dict[str, float | int]] = []
    exact_rows: list[dict[str, float | int]] = []
    for i, a in enumerate(A, start=1):
        coeff = candidate_coefficients(a, "fourier_ground")
        energy, residual = rayleigh_and_residual(a, coeff, x)
        exact_mathieu_energy = float(mathieu_a(0, 2.0 * a) / 4.0)
        exact_rows.append(
            {
                "coordinate": i,
                "a_i": a,
                "fourier_energy": energy,
                "mathieu_a0_over_4": exact_mathieu_energy,
                "abs_difference": abs(energy - exact_mathieu_energy),
                "fourier_residual_l2": residual,
            }
        )
        for n, value in enumerate(coeff):
            coefficient_rows.append({"coordinate": i, "n": n, "cosine_basis_coefficient": value})
    write_csv(exact_rows, OUT / "one_dimensional_validation.csv")
    write_csv(coefficient_rows, OUT / "fourier_coefficients.csv")

    mathieu_sum = sum(row["mathieu_a0_over_4"] for row in exact_rows)
    convergence_rows: list[dict[str, float | int]] = []
    for cutoff in (2, 4, 6, 8, 10, 12):
        spectral_sum = sum(float(eigh(hamiltonian(a, cutoff), eigvals_only=True)[0]) for a in A)
        convergence_rows.append(
            {
                "max_cosine_mode": cutoff,
                "lambda_spectral": spectral_sum,
                "abs_error_vs_mathieu_sum": abs(spectral_sum - mathieu_sum),
            }
        )
    write_csv(convergence_rows, OUT / "fourier_convergence.csv")

    fig, axes = plt.subplots(1, 2, figsize=(12, 4.4), constrained_layout=True)
    indices = np.arange(1, len(A) + 1)
    for kind, style in zip(candidates, ["o-", "s-", "^-", "d-"], strict=True):
        axes[0].semilogy(indices, all_residuals[kind], style, label=kind.replace("_", " "))
    axes[0].set(xlabel="coordinate i", ylabel="1D residual L2 norm", title="Residual decrease by ansatz iteration")
    axes[0].legend(fontsize=8)
    for i in (1, 4, 10):
        a = A[i - 1]
        exact = evaluate(candidate_coefficients(a, "fourier_ground"), x)
        third = evaluate(candidate_coefficients(a, "third_order"), x)
        axes[1].plot(x, exact, label=f"exact Fourier, i={i}, a={a:.3f}")
        axes[1].plot(x, third, "--", alpha=0.8, label=f"third order, i={i}")
    axes[1].set(xlabel="x", ylabel="normalized factor phi_i(x)", title="Representative 1D ground-state factors")
    axes[1].legend(fontsize=7)
    fig.savefig(OUT / "ansatz_diagnostics.png", dpi=180)
    plt.close(fig)

    print("candidate metrics")
    for row in rows:
        print(row)
    print(f"fourier lambda = {reference:.15g}")
    print(f"Mathieu sum lambda = {mathieu_sum:.15g}")
    print(f"maximum Fourier-vs-Mathieu 1D mismatch = {max(row['abs_difference'] for row in exact_rows):.3e}")


if __name__ == "__main__":
    main()
