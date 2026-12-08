"""Reproducible analysis of the second periodic eigenpair.

The script compares three successive elementary ansatz families against a
high-order Fourier-Galerkin reference, and records convergence and residual
diagnostics.  All Fourier bases are orthonormal in the mean-square inner
product (1 / (2*pi)) integral_0^{2*pi} f*g dx.
"""

from __future__ import annotations

import csv
from dataclasses import dataclass
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from numpy.typing import NDArray
from scipy.linalg import eigh
from scipy.optimize import least_squares, minimize_scalar
from scipy.special import mathieu_b

OUT = Path(__file__).resolve().parent
A = 5.0
Q = A / 2.0
N_GRID = 2**15


@dataclass(frozen=True)
class Metrics:
    name: str
    eigenvalue: float
    eigenvalue_error: float
    function_l2_error: float
    residual_l2: float
    max_pointwise_error: float


def sine_odd_matrix(size: int) -> NDArray[np.float64]:
    """Galerkin matrix in {sqrt(2) sin((2*j+1)x)}."""
    frequencies = 2 * np.arange(size) + 1
    matrix = np.diag(frequencies.astype(float) ** 2)
    matrix[0, 0] -= A / 2.0
    idx = np.arange(size - 1)
    matrix[idx, idx + 1] = A / 2.0
    matrix[idx + 1, idx] = A / 2.0
    return matrix


def cosine_even_matrix(size: int) -> NDArray[np.float64]:
    """Galerkin matrix in {1, sqrt(2) cos(2x), ...}."""
    frequencies = 2 * np.arange(size)
    matrix = np.diag(frequencies.astype(float) ** 2)
    matrix[0, 1] = A / np.sqrt(2.0)
    matrix[1, 0] = A / np.sqrt(2.0)
    if size > 2:
        idx = np.arange(1, size - 1)
        matrix[idx, idx + 1] = A / 2.0
        matrix[idx + 1, idx] = A / 2.0
    return matrix


def cosine_odd_matrix(size: int) -> NDArray[np.float64]:
    """Galerkin matrix in {sqrt(2) cos((2*j+1)x)}."""
    frequencies = 2 * np.arange(size) + 1
    matrix = np.diag(frequencies.astype(float) ** 2)
    matrix[0, 0] += A / 2.0
    idx = np.arange(size - 1)
    matrix[idx, idx + 1] = A / 2.0
    matrix[idx + 1, idx] = A / 2.0
    return matrix


def sine_even_matrix(size: int) -> NDArray[np.float64]:
    """Galerkin matrix in {sqrt(2) sin(2x), sqrt(2) sin(4x), ...}."""
    frequencies = 2 * np.arange(1, size + 1)
    matrix = np.diag(frequencies.astype(float) ** 2)
    idx = np.arange(size - 1)
    matrix[idx, idx + 1] = A / 2.0
    matrix[idx + 1, idx] = A / 2.0
    return matrix


def normalize_samples(values: NDArray[np.float64]) -> NDArray[np.float64]:
    return values / np.sqrt(np.mean(values**2))


def spectral_operator(
    values: NDArray[np.float64], x: NDArray[np.float64]
) -> NDArray[np.float64]:
    frequencies = np.fft.fftfreq(values.size, d=1.0 / values.size)
    second_derivative = np.fft.ifft(-(frequencies**2) * np.fft.fft(values)).real
    return -second_derivative + A * np.cos(2.0 * x) * values


def reference_solution(
    size: int, x: NDArray[np.float64]
) -> tuple[float, NDArray[np.float64], NDArray[np.float64]]:
    eigenvalues, eigenvectors = eigh(sine_odd_matrix(size))
    coeffs = eigenvectors[:, 0]
    if coeffs[0] < 0.0:
        coeffs = -coeffs
    frequencies = 2 * np.arange(size) + 1
    psi = np.sqrt(2.0) * np.sin(np.outer(x, frequencies)) @ coeffs
    return float(eigenvalues[0]), coeffs, psi


def evaluate(
    name: str,
    psi: NDArray[np.float64],
    x: NDArray[np.float64],
    lambda_ref: float,
    psi_ref: NDArray[np.float64],
) -> Metrics:
    psi = normalize_samples(psi)
    if np.mean(psi * psi_ref) < 0.0:
        psi = -psi
    h_psi = spectral_operator(psi, x)
    eigenvalue = float(np.mean(psi * h_psi))
    residual = h_psi - eigenvalue * psi
    return Metrics(
        name=name,
        eigenvalue=eigenvalue,
        eigenvalue_error=abs(eigenvalue - lambda_ref),
        function_l2_error=float(np.sqrt(np.mean((psi - psi_ref) ** 2))),
        residual_l2=float(np.sqrt(np.mean(residual**2))),
        max_pointwise_error=float(np.max(np.abs(psi - psi_ref))),
    )


def exp_ansatz(
    x: NDArray[np.float64], beta: float, gamma: float = 0.0
) -> NDArray[np.float64]:
    return normalize_samples(
        np.sin(x) * np.exp(-beta * np.cos(2.0 * x) - gamma * np.cos(4.0 * x))
    )


def main() -> None:
    x = 2.0 * np.pi * np.arange(N_GRID) / N_GRID
    lambda_ref, coeffs_ref, psi_ref = reference_solution(80, x)
    psi_ref = normalize_samples(psi_ref)

    # Establish global periodic ordering using the four invariant sectors.
    sector_spectra = {
        "even, pi-periodic (cos 2jx)": eigh(
            cosine_even_matrix(80), eigvals_only=True, subset_by_index=[0, 2]
        ),
        "odd, pi-antiperiodic (sin (2j+1)x)": eigh(
            sine_odd_matrix(80), eigvals_only=True, subset_by_index=[0, 2]
        ),
        "even, pi-antiperiodic (cos (2j+1)x)": eigh(
            cosine_odd_matrix(80), eigvals_only=True, subset_by_index=[0, 2]
        ),
        "odd, pi-periodic (sin 2(j+1)x)": eigh(
            sine_even_matrix(80), eigvals_only=True, subset_by_index=[0, 2]
        ),
    }
    ordered = sorted(
        (float(value), sector, rank)
        for sector, values in sector_spectra.items()
        for rank, value in enumerate(values)
    )

    # Iteration 1: the symmetry-minimal one-harmonic ansatz.
    psi_one = np.sqrt(2.0) * np.sin(x)

    # Iteration 2: the two-mode Ritz eigenvector; its eigenvalue is available
    # in closed form as (15 - sqrt(541))/4.
    _, vectors_two = eigh(sine_odd_matrix(2))
    coeffs_two = vectors_two[:, 0]
    if coeffs_two[0] < 0.0:
        coeffs_two = -coeffs_two
    psi_two = np.sqrt(2.0) * (
        coeffs_two[0] * np.sin(x) + coeffs_two[1] * np.sin(3.0 * x)
    )

    # Iteration 3a: localized one-parameter exponential. Compare fitting the
    # wavefunction with minimizing the Rayleigh quotient.
    fit_beta = minimize_scalar(
        lambda beta: np.mean((exp_ansatz(x, beta) - psi_ref) ** 2),
        bounds=(0.0, 2.0),
        method="bounded",
        options={"xatol": 1e-13},
    )
    energy_beta = minimize_scalar(
        lambda beta: np.mean(
            exp_ansatz(x, beta) * spectral_operator(exp_ansatz(x, beta), x)
        ),
        bounds=(0.0, 2.0),
        method="bounded",
        options={"xatol": 1e-12},
    )
    psi_exp_fit = exp_ansatz(x, float(fit_beta.x))
    psi_exp_energy = exp_ansatz(x, float(energy_beta.x))

    # Iteration 3b: add the next symmetry-allowed shape term and fit either in
    # waveform L2 or by collocation of the eigen-equation (with lambda fitted).
    fit_two_exp = least_squares(
        lambda pars: exp_ansatz(x, pars[0], pars[1]) - psi_ref,
        x0=np.array([float(fit_beta.x), 0.0]),
        xtol=1e-13,
        ftol=1e-13,
        gtol=1e-13,
        max_nfev=100,
    )
    sample = np.arange(0, N_GRID, 8)

    def residual_fit(pars: NDArray[np.float64]) -> NDArray[np.float64]:
        psi = exp_ansatz(x, pars[0], pars[1])
        return (spectral_operator(psi, x) - pars[2] * psi)[sample]

    fit_residual = least_squares(
        residual_fit,
        x0=np.array([fit_two_exp.x[0], fit_two_exp.x[1], lambda_ref]),
        xtol=1e-12,
        ftol=1e-12,
        gtol=1e-12,
        max_nfev=100,
    )
    psi_two_exp = exp_ansatz(x, fit_two_exp.x[0], fit_two_exp.x[1])
    psi_two_exp_resid = exp_ansatz(x, fit_residual.x[0], fit_residual.x[1])

    # Also show the transparent three-harmonic Galerkin truncation.
    _, vectors_three = eigh(sine_odd_matrix(3))
    coeffs_three = vectors_three[:, 0]
    if coeffs_three[0] < 0.0:
        coeffs_three = -coeffs_three
    psi_three = np.sqrt(2.0) * sum(
        coeffs_three[j] * np.sin((2 * j + 1) * x) for j in range(3)
    )

    _, vectors_six = eigh(sine_odd_matrix(6))
    coeffs_six = vectors_six[:, 0]
    if coeffs_six[0] < 0.0:
        coeffs_six = -coeffs_six
    psi_six = np.sqrt(2.0) * sum(
        coeffs_six[j] * np.sin((2 * j + 1) * x) for j in range(6)
    )

    candidates = [
        ("1 harmonic", psi_one),
        ("2 harmonics (Ritz)", psi_two),
        ("exp, waveform fit", psi_exp_fit),
        ("exp, energy fit", psi_exp_energy),
        ("exp+cos4, waveform fit", psi_two_exp),
        ("exp+cos4, residual fit", psi_two_exp_resid),
        ("3 harmonics (Ritz)", psi_three),
        ("6 harmonics (Ritz)", psi_six),
    ]
    metrics = [evaluate(name, psi, x, lambda_ref, psi_ref) for name, psi in candidates]

    # Galerkin convergence and Mathieu characteristic-value cross-check.
    convergence = []
    for size in [1, 2, 3, 4, 6, 8, 12, 20, 40, 80]:
        value = float(eigh(sine_odd_matrix(size), eigvals_only=True)[0])
        convergence.append((size, value, abs(value - lambda_ref)))
    scipy_value = float(mathieu_b(1, Q))

    with (OUT / "metrics.csv").open("w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle)
        writer.writerow(Metrics.__annotations__.keys())
        for item in metrics:
            writer.writerow(
                [
                    item.name,
                    f"{item.eigenvalue:.15g}",
                    f"{item.eigenvalue_error:.8e}",
                    f"{item.function_l2_error:.8e}",
                    f"{item.residual_l2:.8e}",
                    f"{item.max_pointwise_error:.8e}",
                ]
            )

    with (OUT / "convergence.csv").open("w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle)
        writer.writerow(["basis_size", "eigenvalue", "absolute_error"])
        for row in convergence:
            writer.writerow([row[0], f"{row[1]:.16g}", f"{row[2]:.8e}"])

    with (OUT / "fit_parameters.txt").open("w", encoding="utf-8") as handle:
        handle.write(f"lambda_reference = {lambda_ref:.16g}\n")
        handle.write(f"scipy_mathieu_b_1 = {scipy_value:.16g}\n")
        handle.write(f"reference_coefficients = {coeffs_ref[:10].tolist()}\n")
        handle.write(f"two_mode_coefficients = {coeffs_two.tolist()}\n")
        handle.write(f"three_mode_coefficients = {coeffs_three.tolist()}\n")
        handle.write(f"six_mode_coefficients = {coeffs_six.tolist()}\n")
        handle.write(f"beta_waveform = {fit_beta.x:.16g}\n")
        handle.write(f"beta_energy = {energy_beta.x:.16g}\n")
        handle.write(f"beta_gamma_waveform = {fit_two_exp.x.tolist()}\n")
        handle.write(f"beta_gamma_lambda_residual = {fit_residual.x.tolist()}\n")
        handle.write("\nordered_low_spectrum:\n")
        for value, sector, rank in ordered[:8]:
            handle.write(f"{value:.16g} | {sector} | local rank {rank}\n")

    # Plot eigenfunction and errors for the most interpretable iterations.
    plot_candidates = [candidates[i] for i in [0, 1, 4, 6]]
    fig, axes = plt.subplots(2, 1, figsize=(9, 7), sharex=True)
    axes[0].plot(x, psi_ref, color="black", linewidth=2.2, label="reference / Mathieu")
    for name, psi in plot_candidates:
        psi_norm = normalize_samples(psi)
        axes[0].plot(x, psi_norm, linewidth=1.2, label=name)
        axes[1].plot(x, psi_norm - psi_ref, linewidth=1.2, label=name)
    axes[0].set_ylabel(r"$\psi(x)$")
    axes[0].set_title(rf"Second eigenfunction; $\lambda_2={lambda_ref:.12f}$, $a=5$")
    axes[0].legend(ncol=2, fontsize=8)
    axes[0].grid(alpha=0.25)
    axes[1].set_xlabel(r"$x$")
    axes[1].set_ylabel("ansatz - reference")
    axes[1].grid(alpha=0.25)
    axes[1].legend(ncol=2, fontsize=8)
    fig.tight_layout()
    fig.savefig(OUT / "ansatz_comparison.png", dpi=180)
    plt.close(fig)

    fig, ax = plt.subplots(figsize=(7, 4.5))
    sizes = np.array([row[0] for row in convergence])
    errors = np.array([max(row[2], 1e-16) for row in convergence])
    ax.semilogy(sizes, errors, "o-")
    ax.set_xlabel("odd-sine Galerkin basis size")
    ax.set_ylabel(r"$|\lambda_N-\lambda_{80}|$")
    ax.set_title("Fourier-Galerkin convergence for the second eigenvalue")
    ax.grid(alpha=0.3)
    fig.tight_layout()
    fig.savefig(OUT / "galerkin_convergence.png", dpi=180)
    plt.close(fig)

    # Robustness assertions: reference agrees with the independent special
    # function and is globally the second eigenvalue.
    assert abs(lambda_ref - scipy_value) < 2e-12
    assert abs(ordered[1][0] - lambda_ref) < 2e-12
    assert ordered[0][0] < ordered[1][0] < ordered[2][0]
    assert abs(np.mean(psi_ref**2) - 1.0) < 2e-13


if __name__ == "__main__":
    main()
