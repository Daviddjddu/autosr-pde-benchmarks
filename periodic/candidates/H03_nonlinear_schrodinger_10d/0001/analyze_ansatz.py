"""Reproducible diagnostics for the 10D nonlinear eigenpair ansatz.

The script deliberately records three iterations:
1. a constant normalized state;
2. a fitted normalized exponential family;
3. the coefficient-matched exact member, with robustness checks.
"""

from __future__ import annotations

import csv
from dataclasses import dataclass
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from scipy.optimize import minimize_scalar
from scipy.special import i0, i1, iv
from scipy.stats import qmc

D = 10
C = 1.0511402766738
N_SAMPLES = 2**17
SEED = 20261026
WORKDIR = Path(__file__).resolve().parent


@dataclass(frozen=True)
class Metrics:
    candidate: str
    beta: float
    amplitude: float
    eigenvalue: float
    rms_pde_residual: float
    relative_rms_residual: float
    max_abs_pde_residual: float
    std_local_eigenvalue: float


def sample_domain(n_samples: int = N_SAMPLES, seed: int = SEED) -> np.ndarray:
    """Scrambled Sobol points on [0, 2*pi]^D."""
    if n_samples <= 0 or n_samples & (n_samples - 1):
        raise ValueError("n_samples must be a positive power of two")
    sampler = qmc.Sobol(d=D, scramble=True, seed=seed)
    return 2.0 * np.pi * sampler.random_base2(int(np.log2(n_samples)))


def normalized_amplitude(beta: float) -> float:
    """Amplitude A such that the domain mean of (A exp(beta sum cos x))^2 is 1."""
    return float(i0(2.0 * beta) ** (-D / 2.0))


def fields(x: np.ndarray, beta: float, amplitude: float | None = None) -> tuple[np.ndarray, ...]:
    """Return psi, local eigenvalue, and L(psi) for the exponential family."""
    if amplitude is None:
        amplitude = normalized_amplitude(beta)
    sum_cos = np.cos(x).sum(axis=1)
    sum_sin_sq = np.square(np.sin(x)).sum(axis=1)
    psi = amplitude * np.exp(beta * sum_cos)
    laplacian_over_psi = beta**2 * sum_sin_sq - beta * sum_cos
    potential = (
        -(np.exp((2.0 / D) * sum_cos) / C**2)
        + sum_sin_sq / D**2
        - sum_cos / D
        - 3.0
    )
    local_eigenvalue = -laplacian_over_psi + psi**2 + potential
    operator_psi = local_eigenvalue * psi
    return psi, local_eigenvalue, operator_psi


def best_lambda_and_metrics(
    x: np.ndarray, beta: float, amplitude: float | None = None, name: str = "candidate"
) -> Metrics:
    """Use the L2 PDE-residual optimal lambda and calculate diagnostic metrics."""
    if amplitude is None:
        amplitude = normalized_amplitude(beta)
    psi, local_eigenvalue, operator_psi = fields(x, beta, amplitude)
    eigenvalue = float(np.mean(psi * operator_psi) / np.mean(psi**2))
    residual = operator_psi - eigenvalue * psi
    rms = float(np.sqrt(np.mean(residual**2)))
    scale = float(np.sqrt(np.mean(operator_psi**2)))
    return Metrics(
        candidate=name,
        beta=beta,
        amplitude=amplitude,
        eigenvalue=eigenvalue,
        rms_pde_residual=rms,
        relative_rms_residual=rms / scale,
        max_abs_pde_residual=float(np.max(np.abs(residual))),
        std_local_eigenvalue=float(np.std(local_eigenvalue)),
    )


def objective_pde(x: np.ndarray, beta: float) -> float:
    return best_lambda_and_metrics(x, beta).rms_pde_residual


def objective_local(x: np.ndarray, beta: float) -> float:
    """RMS after dividing the PDE by positive psi (local-eigenvalue fit)."""
    _, local_eigenvalue, _ = fields(x, beta)
    return float(np.std(local_eigenvalue))


def reduced_energy(_x: np.ndarray, beta: float) -> float:
    """Exact energy density from separable Bessel-function integrals."""
    amplitude = normalized_amplitude(beta)
    bessel_0 = i0(2.0 * beta)
    bessel_1 = i1(2.0 * beta)
    bessel_2 = iv(2, 2.0 * beta)
    weighted_sin_sq = 0.5 * (1.0 - bessel_2 / bessel_0)
    weighted_cos = bessel_1 / bessel_0
    mean_grad_sq = D * beta**2 * weighted_sin_sq
    mean_psi_fourth = amplitude**4 * i0(4.0 * beta) ** D
    mean_q_sq_psi_sq = (
        amplitude**2 * i0(2.0 * beta + 2.0 / D) ** D / C**2
    )
    mean_geometric_potential_psi_sq = weighted_sin_sq / D - weighted_cos
    mean_potential_psi_sq = (
        -mean_q_sq_psi_sq + mean_geometric_potential_psi_sq - 3.0
    )
    return float(
        0.5 * mean_grad_sq
        + 0.25 * mean_psi_fourth
        + 0.5 * mean_potential_psi_sq
    )


def optimize_bounded(function, x: np.ndarray) -> tuple[float, float]:
    result = minimize_scalar(
        lambda beta: function(x, float(beta)),
        bounds=(-0.05, 0.25),
        method="bounded",
        options={"xatol": 1e-13, "maxiter": 500},
    )
    if not result.success:
        raise RuntimeError(result.message)
    return float(result.x), float(result.fun)


def write_csv(path: Path, rows: list[dict[str, object]]) -> None:
    if not rows:
        raise ValueError("rows cannot be empty")
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def main() -> None:
    x = sample_domain()
    exact_beta = 1.0 / D
    exact_amplitude = 1.0 / C
    normalization_amplitude = normalized_amplitude(exact_beta)

    # Iteration 1: the simplest normalized positive periodic state.
    constant_metrics = best_lambda_and_metrics(x, 0.0, 1.0, "1: constant psi=1")

    # Iteration 2: fit the normalized exponential family in three formulations.
    beta_pde, value_pde = optimize_bounded(objective_pde, x)
    beta_local, value_local = optimize_bounded(objective_local, x)
    beta_energy, value_energy = optimize_bounded(reduced_energy, x)
    fitted_metrics = best_lambda_and_metrics(
        x, beta_pde, name="2: fitted normalized exponential"
    )

    # Iteration 3: match both the differential and nonlinear cancellation terms.
    exact_metrics = best_lambda_and_metrics(
        x, exact_beta, exact_amplitude, "3: coefficient-matched exact state"
    )

    metrics_rows = [vars(item) for item in (constant_metrics, fitted_metrics, exact_metrics)]
    write_csv(WORKDIR / "candidate_metrics.csv", metrics_rows)

    objective_rows = [
        {"formulation": "absolute PDE residual", "beta": beta_pde, "objective": value_pde},
        {
            "formulation": "divided PDE / local eigenvalue variance",
            "beta": beta_local,
            "objective": value_local,
        },
        {"formulation": "constrained energy", "beta": beta_energy, "objective": value_energy},
    ]
    write_csv(WORKDIR / "fit_objectives.csv", objective_rows)

    # Scan near the exact beta to expose conditioning and uniqueness of the optimum.
    beta_grid = np.linspace(0.07, 0.13, 241)
    pde_values = np.array([objective_pde(x, beta) for beta in beta_grid])
    local_values = np.array([objective_local(x, beta) for beta in beta_grid])
    energy_values = np.array([reduced_energy(x, beta) for beta in beta_grid])
    scan_rows = [
        {
            "beta": beta,
            "rms_pde_residual": pde,
            "std_local_eigenvalue": local,
            "energy_density": energy,
        }
        for beta, pde, local, energy in zip(
            beta_grid, pde_values, local_values, energy_values, strict=True
        )
    ]
    write_csv(WORKDIR / "beta_scan.csv", scan_rows)

    fig, axes = plt.subplots(1, 3, figsize=(14, 4.2))
    axes[0].semilogy(beta_grid, np.maximum(pde_values, 1e-16), color="tab:blue")
    axes[0].set_ylabel("RMS PDE residual")
    axes[1].semilogy(beta_grid, np.maximum(local_values, 1e-16), color="tab:orange")
    axes[1].set_ylabel("SD of local eigenvalue")
    axes[2].plot(beta_grid, energy_values - np.min(energy_values), color="tab:green")
    axes[2].set_ylabel("Energy density above scan minimum")
    for axis in axes:
        axis.axvline(exact_beta, linestyle="--", color="black", linewidth=1)
        axis.set_xlabel(r"$\beta$")
        axis.grid(alpha=0.25)
    fig.suptitle(
        r"Normalized ansatz $\psi_\beta=I_0(2\beta)^{-5}"
        r"\exp(\beta\sum_i\cos x_i)$; exact $\beta=0.1$"
    )
    fig.tight_layout()
    fig.savefig(WORKDIR / "beta_objectives.png", dpi=180)
    plt.close(fig)

    # Pointwise exact residual and a deliberately perturbed coefficient comparison.
    psi_exact, local_exact, operator_exact = fields(x, exact_beta, exact_amplitude)
    exact_residual = operator_exact + 3.0 * psi_exact
    perturbed_beta = exact_beta + 1e-3
    psi_perturbed, local_perturbed, operator_perturbed = fields(x, perturbed_beta)
    lambda_perturbed = np.mean(psi_perturbed * operator_perturbed) / np.mean(psi_perturbed**2)
    perturbed_residual = operator_perturbed - lambda_perturbed * psi_perturbed

    fig, axes = plt.subplots(1, 2, figsize=(11, 4.2))
    axes[0].hist(exact_residual, bins=80, color="tab:blue")
    axes[0].set_xlabel(r"$-\Delta\psi+\psi^3+V\psi+3\psi$")
    axes[0].set_ylabel("Sobol sample count")
    axes[0].set_title(
        r"Exact: $\psi=c^{-1}e^{\sum_i\cos(x_i)/10}$, $\lambda=-3$"
        f"\nmax |residual|={np.max(np.abs(exact_residual)):.2e}"
    )
    axes[1].scatter(
        local_perturbed[::16], perturbed_residual[::16], s=2, alpha=0.2, color="tab:red"
    )
    axes[1].set_xlabel("local eigenvalue for beta=0.101")
    axes[1].set_ylabel("PDE residual")
    axes[1].set_title("Sensitivity to a 1% exponent perturbation")
    axes[1].grid(alpha=0.25)
    fig.tight_layout()
    fig.savefig(WORKDIR / "residual_diagnostics.png", dpi=180)
    plt.close(fig)

    # Robustness across independent scrambled Sobol samples and several sample sizes.
    robustness_rows: list[dict[str, object]] = []
    for seed in (7, 101, 20261026):
        for sample_power in (12, 14, 16):
            x_check = sample_domain(2**sample_power, seed)
            fitted_beta, fitted_value = optimize_bounded(objective_pde, x_check)
            exact_check = best_lambda_and_metrics(
                x_check, exact_beta, exact_amplitude, "exact"
            )
            robustness_rows.append(
                {
                    "seed": seed,
                    "n_samples": 2**sample_power,
                    "fitted_beta": fitted_beta,
                    "fitted_beta_error": fitted_beta - exact_beta,
                    "fitted_rms_residual": fitted_value,
                    "exact_lambda": exact_check.eigenvalue,
                    "exact_rms_residual": exact_check.rms_pde_residual,
                    "exact_max_abs_residual": exact_check.max_abs_pde_residual,
                }
            )
    write_csv(WORKDIR / "robustness.csv", robustness_rows)

    summary_rows = [
        {"quantity": "given_c", "value": C},
        {"quantity": "normalization_c=I0(0.2)^5", "value": i0(0.2) ** 5},
        {"quantity": "1/c", "value": 1.0 / C},
        {"quantity": "normalization_amplitude", "value": normalization_amplitude},
        {"quantity": "amplitude_mismatch", "value": exact_amplitude - normalization_amplitude},
        {
            "quantity": "literal_relative_normalization_error",
            "value": (i0(0.2) ** 5 / C) ** 2 - 1.0,
        },
        {"quantity": "analytic_exact_mean_psi_squared", "value": 1.0},
        {"quantity": "sample_exact_mean_psi_squared", "value": float(np.mean(psi_exact**2))},
        {"quantity": "exact_max_local_lambda_error", "value": float(np.max(np.abs(local_exact + 3.0)))},
    ]
    write_csv(WORKDIR / "normalization_checks.csv", summary_rows)

    print("Three candidate iterations evaluated.")
    for row in metrics_rows:
        print(row)
    print("Multiple fitting formulations:")
    for row in objective_rows:
        print(row)
    print(f"given c - I0(0.2)^5 = {C - i0(0.2) ** 5:.3e}")


if __name__ == "__main__":
    main()
