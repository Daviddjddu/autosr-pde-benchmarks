"""Iteration 3: exact Mathieu ansatz and independent numerical cross-checks."""

import csv
import json

import matplotlib.pyplot as plt
import numpy as np
from scipy import optimize, special

from spectral_model import (
    candidate_metrics,
    conventional_coefficients,
    evaluate_factor,
    ground_state,
    hamiltonian_tridiagonal,
)

AMPLITUDES = np.array(
    [
        0.162944737278636,
        0.181158387415124,
        0.025397363258701,
        0.182675171227804,
        0.126471849245082,
    ]
)


def dense_hamiltonian(a: float, modes: int) -> np.ndarray:
    diagonal, off_diagonal = hamiltonian_tridiagonal(a, modes)
    matrix = np.diag(diagonal)
    matrix += np.diag(off_diagonal, 1) + np.diag(off_diagonal, -1)
    return matrix


def residual_fit(a: float, initial: np.ndarray) -> tuple[float, np.ndarray, int]:
    """Fit Hq=mu*q plus unit norm as an overdetermined residual problem."""
    matrix = dense_hamiltonian(a, initial.size)
    direct_mu = float(initial @ matrix @ initial)

    def residual(z: np.ndarray) -> np.ndarray:
        q, mu = z[:-1], z[-1]
        return np.r_[matrix @ q - mu * q, np.dot(q, q) - 1.0]

    result = optimize.least_squares(
        residual,
        np.r_[initial, direct_mu],
        xtol=1e-14,
        ftol=1e-14,
        gtol=1e-14,
        max_nfev=2000,
    )
    q = result.x[:-1]
    if q[0] < 0:
        q *= -1
    return float(result.x[-1]), q, int(result.nfev)


def rayleigh_fit(a: float, initial: np.ndarray) -> tuple[float, np.ndarray, int]:
    """Minimize the Rayleigh quotient on a q0>0 coordinate chart."""
    matrix = dense_hamiltonian(a, initial.size)

    def unpack(y: np.ndarray) -> np.ndarray:
        denominator = np.sqrt(1.0 + np.dot(y, y))
        return np.r_[1.0 / denominator, y / denominator]

    def objective(y: np.ndarray) -> float:
        q = unpack(y)
        return float(q @ matrix @ q)

    def gradient(y: np.ndarray) -> np.ndarray:
        unnormalized = np.r_[1.0, y]
        norm_sq = float(np.dot(unnormalized, unnormalized))
        energy = float(unnormalized @ matrix @ unnormalized / norm_sq)
        return 2.0 * (matrix @ unnormalized - energy * unnormalized)[1:] / norm_sq

    start = initial[1:] / initial[0]
    result = optimize.minimize(
        objective,
        start,
        jac=gradient,
        method="BFGS",
        options={"gtol": 1e-12, "maxiter": 2000},
    )
    q = unpack(result.x)
    return float(objective(result.x)), q, int(result.nit)


def main() -> None:
    reference_modes = 64
    references = [ground_state(float(a), reference_modes) for a in AMPLITUDES]
    mathieu_values = [float(special.mathieu_a(0, 2.0 * a) / 4.0) for a in AMPLITUDES]

    convergence_rows = []
    for modes in [4, 6, 8, 10, 12, 16, 24, 32, 48, 64]:
        values = [ground_state(float(a), modes)[0] for a in AMPLITUDES]
        convergence_rows.append(
            (
                modes,
                sum(values),
                abs(sum(values) - sum(mathieu_values)),
                max(abs(value - exact) for value, exact in zip(values, mathieu_values, strict=True)),
            )
        )
    with open("iteration3_convergence.csv", "w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle)
        writer.writerow(["modes", "lambda", "sum_abs_error", "max_1d_abs_error"])
        writer.writerows(convergence_rows)

    formulation_rows = []
    fit_modes = 10
    for index, a in enumerate(AMPLITUDES, start=1):
        direct_mu, direct_q = ground_state(float(a), fit_modes)
        initial = np.zeros(fit_modes)
        initial[0] = 1.0
        initial[1] = -a / np.sqrt(2.0)
        initial /= np.linalg.norm(initial)
        least_squares_mu, least_squares_q, nfev = residual_fit(float(a), initial)
        rayleigh_mu, rayleigh_q, nit = rayleigh_fit(float(a), initial)
        exact_mu = mathieu_values[index - 1]
        formulation_rows.append(
            (
                index,
                a,
                exact_mu,
                direct_mu,
                least_squares_mu,
                rayleigh_mu,
                np.max(np.abs(direct_q - least_squares_q)),
                np.max(np.abs(direct_q - rayleigh_q)),
                nfev,
                nit,
            )
        )
    with open("iteration3_formulations.csv", "w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle)
        writer.writerow(
            [
                "dimension",
                "a",
                "mathieu_mu",
                "eigensolver_mu",
                "residual_fit_mu",
                "rayleigh_fit_mu",
                "residual_fit_max_coefficient_difference",
                "rayleigh_fit_max_coefficient_difference",
                "residual_fit_nfev",
                "rayleigh_fit_iterations",
            ]
        )
        writer.writerows(formulation_rows)

    coefficient_rows = []
    truncated_factors = []
    retained_modes = 7
    for index, (a, (mu, q)) in enumerate(zip(AMPLITUDES, references, strict=True), start=1):
        conventional = conventional_coefficients(q)
        coefficient_rows.append((index, a, mu, *conventional[:retained_modes]))
        truncated = q[:retained_modes].copy()
        truncated /= np.linalg.norm(truncated)
        truncated_factors.append(truncated)
    with open("final_fourier_coefficients.csv", "w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle)
        writer.writerow(["dimension", "a", "mu", *(f"b{n}" for n in range(retained_modes))])
        writer.writerows(coefficient_rows)

    exact_lambda = float(sum(mathieu_values))
    metrics = candidate_metrics(AMPLITUDES, truncated_factors, exact_lambda, reference_modes)
    metrics["mathieu_vs_galerkin_max_abs_error"] = max(
        abs(exact - reference[0])
        for exact, reference in zip(mathieu_values, references, strict=True)
    )
    first_excited_gaps = []
    for a in AMPLITUDES:
        diagonal, off_diagonal = hamiltonian_tridiagonal(float(a), 32)
        values = np.linalg.eigvalsh(
            np.diag(diagonal) + np.diag(off_diagonal, 1) + np.diag(off_diagonal, -1)
        )
        first_excited_gaps.append(float(values[1] - values[0]))
    metrics["minimum_even_sector_spectral_gap"] = min(first_excited_gaps)
    with open("iteration3_metrics.json", "w", encoding="utf-8") as handle:
        json.dump(metrics, handle, indent=2)

    x = np.linspace(0.0, 2.0 * np.pi, 700)
    fig, ax = plt.subplots(figsize=(7.2, 4.8))
    for index, ((_, q), a) in enumerate(zip(references, AMPLITUDES, strict=True), start=1):
        ax.plot(x, evaluate_factor(q, x), label=rf"$i={index}$, $a_i={a:.4f}$")
    ax.set_xlabel(r"$x_i$")
    ax.set_ylabel(r"$\phi_{a_i}(x_i)$")
    ax.set_title("Normalized one-dimensional factors in the exact product ansatz")
    ax.legend(ncol=2, fontsize=8)
    ax.grid(alpha=0.2)
    fig.tight_layout()
    fig.savefig("iteration3_factors.png", dpi=180)
    plt.close(fig)

    convergence = np.asarray(convergence_rows)
    fig, ax = plt.subplots(figsize=(7.2, 4.4))
    ax.semilogy(convergence[:, 0], np.maximum(convergence[:, 2], 1e-18), "o-")
    ax.set_xlabel("cosine modes per 1D factor")
    ax.set_ylabel(r"$|\lambda_K-\lambda_{\rm Mathieu}|$")
    ax.set_title("Fourier--Galerkin convergence to the exact Mathieu eigenvalue")
    ax.grid(alpha=0.25)
    fig.tight_layout()
    fig.savefig("iteration3_convergence.png", dpi=180)
    plt.close(fig)


if __name__ == "__main__":
    main()
