"""Reproducible diagnostics for the 10D periodic Fokker--Planck ansatz."""

from __future__ import annotations

import csv
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from scipy import optimize, special
from scipy.special import logsumexp
from scipy.stats import qmc

OUT = Path(__file__).resolve().parent
C = np.array([0.1, 0.3, 0.2, 0.5, 0.2, 0.1, 0.3, 0.4, 0.2, 0.2])
DIM = C.size
TWO_PI = 2.0 * np.pi
SEED = 20261026


def fields(x: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Return V, grad(V), and Laplacian(V) for points in the last axis."""
    s = np.sum(C * np.cos(x), axis=-1)
    sin_s = np.sin(s)
    cos_s = np.cos(s)
    grad_s = -C * np.sin(x)
    grad_v = cos_s[..., None] * grad_s
    lap_v = -sin_s * np.sum(grad_s**2, axis=-1) - cos_s * np.sum(C * np.cos(x), axis=-1)
    return sin_s, grad_v, lap_v


def bessel_mean_exp_minus_2v(max_n: int) -> float:
    """Fourier--Bessel value of E[exp(-2 sin(sum c_i cos X_i))]."""
    n = np.arange(1, max_n + 1, dtype=float)
    products = np.prod(special.j0(n[:, None] * C[None, :]), axis=1)
    terms = 2.0 * special.iv(n, 2.0) * np.cos(n * np.pi / 2.0) * products
    return float(special.iv(0, 2.0) + np.sum(terms))


def boltzmann_residual_ratio(
    beta: float, v: np.ndarray, grad_v: np.ndarray, lap_v: np.ndarray
) -> float:
    """RMS PDE residual divided by RMS state for exp(-beta V)."""
    psi = np.exp(-beta * v)
    grad_sq = np.sum(grad_v**2, axis=-1)
    residual = psi * (beta - 1.0) * (lap_v - beta * grad_sq)
    return float(np.sqrt(np.mean(residual**2) / np.mean(psi**2)))


def linearized_residual_ratio(
    v: np.ndarray, grad_v: np.ndarray, lap_v: np.ndarray
) -> float:
    """RMS residual ratio of psi proportional to 1-V."""
    psi = 1.0 - v
    residual = np.sum(grad_v**2, axis=-1) + v * lap_v
    return float(np.sqrt(np.mean(residual**2) / np.mean(psi**2)))


def psi_normalized(x: np.ndarray, amplitude: float) -> np.ndarray:
    """Evaluate the normalized exact ansatz."""
    v, _, _ = fields(x)
    return amplitude * np.exp(-v)


def finite_difference_residual(x: np.ndarray, h: float, amplitude: float) -> float:
    """Independently difference both terms of L psi at sampled points."""
    center = psi_normalized(x, amplitude)
    lap_psi = np.zeros(x.shape[0])
    div_psi_grad_v = np.zeros(x.shape[0])
    for axis in range(DIM):
        xp = x.copy()
        xm = x.copy()
        xp[:, axis] += h
        xm[:, axis] -= h
        psi_p = psi_normalized(xp, amplitude)
        psi_m = psi_normalized(xm, amplitude)
        lap_psi += (psi_p - 2.0 * center + psi_m) / h**2
        _, grad_p, _ = fields(xp)
        _, grad_m, _ = fields(xm)
        div_psi_grad_v += (psi_p * grad_p[:, axis] - psi_m * grad_m[:, axis]) / (
            2.0 * h
        )
    residual = -lap_psi - div_psi_grad_v
    return float(np.sqrt(np.mean(residual**2) / np.mean(center**2)))


def write_csv(path: Path, header: list[str], rows: list[tuple[object, ...]]) -> None:
    with path.open("w", newline="") as handle:
        writer = csv.writer(handle)
        writer.writerow(header)
        writer.writerows(rows)


def main() -> None:
    # One fixed Sobol net supports all comparisons and makes the calculation reproducible.
    sobol = qmc.Sobol(d=DIM, scramble=True, seed=SEED)
    unit = sobol.random_base2(m=19)
    x = TWO_PI * unit
    v, grad_v, lap_v = fields(x)

    # Iteration 1: leading small-potential approximation.
    linear_score = linearized_residual_ratio(v, grad_v, lap_v)

    # Iteration 2: fit beta in exp(-beta V) by the PDE residual, without assuming beta=1.
    objective = lambda beta: boltzmann_residual_ratio(beta, v, grad_v, lap_v)
    beta_fit = optimize.minimize_scalar(
        objective, bounds=(0.25, 1.75), method="bounded", options={"xatol": 1e-13}
    )
    betas = np.linspace(0.5, 1.5, 201)
    beta_scores = np.array([objective(beta) for beta in betas])
    beta_rows = list(zip(betas, beta_scores, strict=True))
    write_csv(
        OUT / "beta_residual.csv",
        ["beta", "relative_rms_pde_residual"],
        beta_rows,
    )

    fig, ax = plt.subplots(figsize=(6.4, 4.2))
    ax.semilogy(betas, np.maximum(beta_scores, 1e-17), color="tab:blue")
    ax.axvline(
        1.0, color="black", linestyle="--", linewidth=1, label=r"exact $\beta=1$"
    )
    ax.set(xlabel=r"$\beta$", ylabel="relative RMS PDE residual")
    ax.set_title(r"Candidate $\psi=A\exp(-\beta V)$")
    ax.grid(alpha=0.25)
    ax.legend()
    fig.tight_layout()
    fig.savefig(OUT / "beta_residual.png", dpi=180)
    plt.close(fig)

    # Iteration 3: determine A by the normalization through two formulations.
    bessel_reference = bessel_mean_exp_minus_2v(80)
    amplitude = bessel_reference**-0.5
    bessel_rows: list[tuple[object, ...]] = []
    for max_n in [0, 2, 4, 6, 8, 10, 12, 16, 20, 30, 40, 60, 80]:
        mean_value = bessel_mean_exp_minus_2v(max_n)
        bessel_rows.append(
            (max_n, mean_value, mean_value**-0.5, abs(mean_value - bessel_reference))
        )
    write_csv(
        OUT / "bessel_convergence.csv",
        ["max_fourier_mode", "mean_exp_minus_2V", "amplitude", "absolute_error"],
        bessel_rows,
    )

    qmc_rows: list[tuple[object, ...]] = []
    for power in range(10, 20):
        values = -2.0 * v[: 2**power]
        direct_mean = float(np.mean(np.exp(values)))
        stable_mean = float(np.exp(logsumexp(values) - np.log(values.size)))
        qmc_rows.append(
            (
                power,
                2**power,
                direct_mean,
                stable_mean,
                direct_mean**-0.5,
                abs(direct_mean - bessel_reference),
            )
        )
    write_csv(
        OUT / "normalization_convergence.csv",
        [
            "power",
            "sobol_points",
            "direct_mean",
            "logsumexp_mean",
            "amplitude",
            "absolute_error_vs_bessel",
        ],
        qmc_rows,
    )

    fig, ax = plt.subplots(figsize=(6.4, 4.2))
    sample_sizes = np.array([row[1] for row in qmc_rows])
    qmc_errors = np.array([row[-1] for row in qmc_rows])
    b_modes = np.array([row[0] for row in bessel_rows[1:]])
    b_errors = np.array([row[-1] for row in bessel_rows[1:]])
    ax.loglog(sample_sizes, qmc_errors, "o-", label="scrambled Sobol")
    ax.loglog(b_modes, np.maximum(b_errors, 1e-18), "s-", label="Fourier–Bessel")
    ax.set(
        xlabel="points or retained Fourier mode", ylabel="absolute normalization error"
    )
    ax.set_title(rf"Normalization convergence; $A={amplitude:.12f}$")
    ax.grid(alpha=0.25, which="both")
    ax.legend()
    fig.tight_layout()
    fig.savefig(OUT / "normalization_convergence.png", dpi=180)
    plt.close(fig)

    # A finite-difference check is independent of the analytic cancellation.
    check_x = x[:2048].copy()
    fd_rows: list[tuple[object, ...]] = []
    for h in [0.2, 0.1, 0.05, 0.025, 0.0125, 0.00625, 0.003125]:
        fd_rows.append((h, finite_difference_residual(check_x, h, amplitude)))
    write_csv(
        OUT / "finite_difference_convergence.csv",
        ["step", "relative_rms_pde_residual"],
        fd_rows,
    )

    fig, ax = plt.subplots(figsize=(6.4, 4.2))
    hs = np.array([row[0] for row in fd_rows])
    fd_errors = np.array([row[1] for row in fd_rows])
    ax.loglog(hs, fd_errors, "o-", label="centered differences")
    ax.loglog(hs, fd_errors[0] * (hs / hs[0]) ** 2, "--", label=r"$O(h^2)$")
    ax.invert_xaxis()
    ax.set(xlabel="finite-difference step", ylabel="relative RMS PDE residual")
    ax.set_title(rf"$\lambda=0$, $\psi={amplitude:.9f}\exp(-V)$")
    ax.grid(alpha=0.25, which="both")
    ax.legend()
    fig.tight_layout()
    fig.savefig(OUT / "finite_difference_convergence.png", dpi=180)
    plt.close(fig)

    summary = [
        ("linear_relative_rms_residual", linear_score),
        ("fitted_beta", beta_fit.x),
        ("fitted_beta_residual", beta_fit.fun),
        ("bessel_mean_exp_minus_2V", bessel_reference),
        ("normalization_amplitude", amplitude),
        ("qmc_2pow19_mean", qmc_rows[-1][2]),
        ("qmc_2pow19_absolute_error", qmc_rows[-1][-1]),
        ("fd_best_relative_rms_residual", min(row[1] for row in fd_rows)),
    ]
    write_csv(OUT / "summary.csv", ["quantity", "value"], summary)
    for key, value in summary:
        print(f"{key}: {value:.16g}")


if __name__ == "__main__":
    main()
