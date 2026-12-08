"""Evaluate three ansatz iterations for the 5D periodic FP eigenproblem.

The script produces all numerical tables and diagnostic plots cited in ansatz.md.
It uses a fixed scrambled-Sobol seed for reproducibility.
"""

from __future__ import annotations

import csv
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from scipy.special import iv, j0
from scipy.stats import qmc

OUT = Path(__file__).resolve().parent
D = 5
C_COEFF = np.array([1.0, 0.8, 0.6, 0.4, 0.2])
SEED = 20261026


def potential_and_derivatives(x: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Return V, grad(V), and Laplacian(V) at points with shape (n, 5)."""
    phase = np.cos(x) @ C_COEFF
    grad_phase = -np.sin(x) * C_COEFF
    lap_phase = -(np.cos(x) @ C_COEFF)
    grad_v = np.cos(phase)[:, None] * grad_phase
    lap_v = np.cos(phase) * lap_phase - np.sin(phase) * np.sum(
        grad_phase**2, axis=1
    )
    return np.sin(phase), grad_v, lap_v


def normalization_series(max_k: int) -> float:
    """Mean of exp(-2 V), using its Fourier-Bessel representation."""
    k = np.arange(1, max_k + 1)
    even_n = 2 * k
    products = np.prod(j0(even_n[:, None] * C_COEFF[None, :]), axis=1)
    return float(iv(0, 2.0) + 2 * np.sum((-1.0) ** k * iv(even_n, 2.0) * products))


def finite_difference_operator(
    x: np.ndarray, h: float, scale: float
) -> tuple[np.ndarray, np.ndarray]:
    """Evaluate L psi by centered differences, with analytic V derivatives."""
    v, grad_v, lap_v = potential_and_derivatives(x)
    psi = scale * np.exp(-v)
    grad_psi = np.zeros_like(x)
    lap_psi = np.zeros(x.shape[0])
    for axis in range(D):
        xp = x.copy()
        xm = x.copy()
        xp[:, axis] = (xp[:, axis] + h) % (2 * np.pi)
        xm[:, axis] = (xm[:, axis] - h) % (2 * np.pi)
        vp = potential_and_derivatives(xp)[0]
        vm = potential_and_derivatives(xm)[0]
        psip = scale * np.exp(-vp)
        psim = scale * np.exp(-vm)
        grad_psi[:, axis] = (psip - psim) / (2 * h)
        lap_psi += (psip - 2 * psi + psim) / h**2
    operator = -lap_psi - np.sum(grad_psi * grad_v, axis=1) - psi * lap_v
    return operator, psi


def write_csv(path: Path, header: list[str], rows: list[list[object]]) -> None:
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle)
        writer.writerow(header)
        writer.writerows(rows)


def main() -> None:
    # Iteration 1: psi=1 is normalized but not a stationary density.
    sampler = qmc.Sobol(d=D, scramble=True, seed=SEED)
    x = 2 * np.pi * sampler.random_base2(m=17)
    v, _, lap_v = potential_and_derivatives(x)
    baseline_residual = -lap_v

    # Iteration 2: exp(-V) makes the PDE residual vanish but is not normalized.
    unnormalized_mean_square = float(np.mean(np.exp(-2 * v)))

    # Iteration 3: determine the scale from a rapidly convergent analytic series.
    k_values = np.arange(0, 13)
    z_values = np.array([normalization_series(int(k)) for k in k_values])
    z_final = normalization_series(30)
    scale = z_final ** -0.5
    normalized_mean_square_qmc = float(np.mean((scale * np.exp(-v)) ** 2))

    iteration_rows = [
        ["1: constant", "1", 0.0, float(np.sqrt(np.mean(baseline_residual**2))), 1.0],
        ["2: stationary", "exp(-V)", 0.0, 0.0, unnormalized_mean_square],
        [
            "3: normalized stationary",
            f"{scale:.16g} exp(-V)",
            0.0,
            0.0,
            normalized_mean_square_qmc,
        ],
    ]
    write_csv(
        OUT / "iteration_summary.csv",
        ["iteration", "psi", "lambda", "analytic_residual_rms", "qmc_mean_psi_squared"],
        iteration_rows,
    )

    # Independent QMC estimates and uncertainty from 16 scrambled replicates.
    replicate_estimates = []
    for rep in range(16):
        rep_sampler = qmc.Sobol(d=D, scramble=True, seed=SEED + rep)
        rep_x = 2 * np.pi * rep_sampler.random_base2(m=16)
        rep_v = potential_and_derivatives(rep_x)[0]
        replicate_estimates.append(float(np.mean(np.exp(-2 * rep_v))))
    qmc_mean = float(np.mean(replicate_estimates))
    qmc_se = float(np.std(replicate_estimates, ddof=1) / np.sqrt(len(replicate_estimates)))
    write_csv(
        OUT / "normalization_results.csv",
        ["method", "mean_exp_minus_2V", "standard_error", "normalization_scale"],
        [
            ["Fourier-Bessel series (k<=30)", z_final, 0.0, scale],
            ["scrambled Sobol (16 x 2^16)", qmc_mean, qmc_se, qmc_mean ** -0.5],
        ],
    )

    # Numerical centered-difference check of the exact analytic cancellation.
    fd_sampler = qmc.Sobol(d=D, scramble=True, seed=SEED + 100)
    fd_x = 2 * np.pi * fd_sampler.random_base2(m=14)
    h_values = 2.0 ** -np.arange(3, 9)
    fd_rows: list[list[object]] = []
    relative_residuals = []
    for h in h_values:
        residual, psi = finite_difference_operator(fd_x, float(h), scale)
        rms = float(np.sqrt(np.mean(residual**2)))
        relative = rms / float(np.sqrt(np.mean(psi**2)))
        relative_residuals.append(relative)
        fd_rows.append([h, rms, relative])
    write_csv(
        OUT / "fd_residual_convergence.csv",
        ["h", "operator_residual_rms", "relative_operator_residual_rms"],
        fd_rows,
    )

    # Plot 1: the successive constraints addressed by the three iterations.
    fig, axes = plt.subplots(1, 2, figsize=(9.2, 3.8))
    axes[0].bar(["constant", "stationary", "normalized"], [
        np.sqrt(np.mean(baseline_residual**2)), 0.0, 0.0
    ], color=["#9e4a3f", "#4c78a8", "#3d8b62"])
    axes[0].set_ylabel("analytic PDE residual RMS")
    axes[0].set_title("PDE constraint")
    axes[1].bar(["constant", "stationary", "normalized"], [
        1.0, unnormalized_mean_square, normalized_mean_square_qmc
    ], color=["#9e4a3f", "#4c78a8", "#3d8b62"])
    axes[1].axhline(1.0, color="black", linestyle="--", linewidth=1)
    axes[1].set_ylabel(r"Sobol estimate of $\langle\psi^2\rangle$")
    axes[1].set_title("Normalization constraint")
    fig.tight_layout()
    fig.savefig(OUT / "iteration_comparison.png", dpi=180)
    plt.close(fig)

    # Plot 2: series convergence for the normalization integral.
    fig, ax = plt.subplots(figsize=(6.0, 4.0))
    ax.semilogy(k_values, np.maximum(np.abs(z_values - z_final), 1e-18), "o-")
    ax.set_xlabel("maximum Fourier index k (harmonic 2k)")
    ax.set_ylabel("absolute error in normalization mean")
    ax.set_title("Fourier-Bessel normalization convergence")
    ax.grid(alpha=0.25)
    fig.tight_layout()
    fig.savefig(OUT / "normalization_convergence.png", dpi=180)
    plt.close(fig)

    # Plot 3: second-order convergence of an independent finite-difference check.
    fig, ax = plt.subplots(figsize=(6.0, 4.0))
    ax.loglog(h_values, relative_residuals, "o-", label="centered difference")
    guide = relative_residuals[0] * (h_values / h_values[0]) ** 2
    ax.loglog(h_values, guide, "--", label=r"$O(h^2)$ guide")
    ax.set_xlabel("finite-difference step h")
    ax.set_ylabel("relative operator residual RMS")
    ax.set_title("Numerical check of exact PDE cancellation")
    ax.grid(alpha=0.25)
    ax.legend()
    fig.tight_layout()
    fig.savefig(OUT / "fd_residual_convergence.png", dpi=180)
    plt.close(fig)

    print(f"normalization mean Z2 = {z_final:.16g}")
    print(f"scale C = {scale:.16g}")
    print(f"QMC Z2 = {qmc_mean:.16g} +/- {qmc_se:.2g}")
    print(f"baseline residual RMS = {np.sqrt(np.mean(baseline_residual**2)):.8g}")
    print(f"unnormalized mean square = {unnormalized_mean_square:.12g}")
    print(f"normalized QMC mean square = {normalized_mean_square_qmc:.12g}")
    print(f"smallest-h relative FD residual = {relative_residuals[-1]:.8g}")


if __name__ == "__main__":
    main()
