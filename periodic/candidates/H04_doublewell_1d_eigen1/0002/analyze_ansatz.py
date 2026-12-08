"""Fit and diagnose compact ansatzes for the periodic Mathieu ground state.

All inner products use the RMS convention
    <f,g> = (1/(2*pi)) integral_0^(2*pi) f(x) g(x) dx,
so the required normalization is simply <psi,psi> = 1.
"""

from __future__ import annotations

import csv
from dataclasses import dataclass
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from numpy.typing import NDArray
from scipy.linalg import eigh
from scipy.optimize import least_squares, minimize, minimize_scalar
from scipy.special import mathieu_a

ROOT = Path(__file__).resolve().parent
POTENTIAL_AMPLITUDE = 5.0


def hamiltonian(n_modes: int, amplitude: float = POTENTIAL_AMPLITUDE) -> NDArray[np.float64]:
    """Return H in the RMS-orthonormal basis 1, sqrt(2) cos(2nx)."""
    h = np.diag((2.0 * np.arange(n_modes)) ** 2)
    h[0, 1] = h[1, 0] = amplitude / np.sqrt(2.0)
    idx = np.arange(1, n_modes - 1)
    h[idx, idx + 1] = amplitude / 2.0
    h[idx + 1, idx] = amplitude / 2.0
    return h


def ground_state(n_modes: int) -> tuple[float, NDArray[np.float64]]:
    values, vectors = eigh(hamiltonian(n_modes), subset_by_index=(0, 0))
    coeff = vectors[:, 0]
    # The ground state is positive and largest at the potential minimum x=pi/2.
    signs = (-1.0) ** np.arange(n_modes)
    if coeff @ np.r_[1.0, np.sqrt(2.0) * signs[1:]] < 0.0:
        coeff = -coeff
    return float(values[0]), coeff


def evaluate_series(coeff: NDArray[np.float64], x: NDArray[np.float64]) -> NDArray[np.float64]:
    n = np.arange(len(coeff))[:, None]
    basis = np.cos(2.0 * n * x[None, :])
    basis[1:] *= np.sqrt(2.0)
    return coeff @ basis


def normalize(values: NDArray[np.float64]) -> NDArray[np.float64]:
    return values / np.sqrt(np.mean(values**2))


def exp_ansatz(params: NDArray[np.float64], x: NDArray[np.float64]) -> NDArray[np.float64]:
    """Normalized exp[-b cos(2x) + c cos(4x)]; c is optional."""
    exponent = -params[0] * np.cos(2.0 * x)
    if len(params) == 2:
        exponent += params[1] * np.cos(4.0 * x)
    return normalize(np.exp(exponent))


def exp_derivatives(
    params: NDArray[np.float64], x: NDArray[np.float64]
) -> tuple[NDArray[np.float64], NDArray[np.float64], NDArray[np.float64]]:
    psi = exp_ansatz(params, x)
    f1 = 2.0 * params[0] * np.sin(2.0 * x)
    f2 = 4.0 * params[0] * np.cos(2.0 * x)
    if len(params) == 2:
        f1 -= 4.0 * params[1] * np.sin(4.0 * x)
        f2 -= 16.0 * params[1] * np.cos(4.0 * x)
    return psi, f1 * psi, (f2 + f1**2) * psi


def rayleigh_from_samples(
    psi: NDArray[np.float64], derivative: NDArray[np.float64], x: NDArray[np.float64]
) -> float:
    return float(np.mean(derivative**2 + POTENTIAL_AMPLITUDE * np.cos(2.0 * x) * psi**2))


@dataclass
class Metrics:
    label: str
    parameters: str
    eigenvalue: float
    energy_error: float
    l2_error: float
    max_error: float
    pde_residual_l2: float
    minimum: float


def series_metrics(
    label: str,
    coeff: NDArray[np.float64],
    x: NDArray[np.float64],
    psi_ref: NDArray[np.float64],
    lambda_ref: float,
) -> Metrics:
    psi = evaluate_series(coeff, x)
    n = np.arange(len(coeff))
    energy = float(coeff @ hamiltonian(len(coeff)) @ coeff)
    second = evaluate_series(coeff * (-(2.0 * n) ** 2), x)
    residual = -second + POTENTIAL_AMPLITUDE * np.cos(2.0 * x) * psi - energy * psi
    return Metrics(
        label,
        ", ".join(f"d{i}={v:.12g}" for i, v in enumerate(coeff)),
        energy,
        energy - lambda_ref,
        float(np.sqrt(np.mean((psi - psi_ref) ** 2))),
        float(np.max(np.abs(psi - psi_ref))),
        float(np.sqrt(np.mean(residual**2))),
        float(np.min(psi)),
    )


def exp_metrics(
    label: str,
    params: NDArray[np.float64],
    x: NDArray[np.float64],
    psi_ref: NDArray[np.float64],
    lambda_ref: float,
) -> Metrics:
    psi, derivative, second = exp_derivatives(params, x)
    energy = rayleigh_from_samples(psi, derivative, x)
    residual = -second + POTENTIAL_AMPLITUDE * np.cos(2.0 * x) * psi - energy * psi
    names = ("b", "c")
    return Metrics(
        label,
        ", ".join(f"{names[i]}={v:.12g}" for i, v in enumerate(params)),
        energy,
        energy - lambda_ref,
        float(np.sqrt(np.mean((psi - psi_ref) ** 2))),
        float(np.max(np.abs(psi - psi_ref))),
        float(np.sqrt(np.mean(residual**2))),
        float(np.min(psi)),
    )


def main() -> None:
    n_grid = 32768
    x = 2.0 * np.pi * np.arange(n_grid) / n_grid
    lambda_spectral, coeff_ref = ground_state(20)
    lambda_ref = float(mathieu_a(0, POTENTIAL_AMPLITUDE / 2.0))
    assert abs(lambda_spectral - lambda_ref) < 1e-12
    psi_ref = evaluate_series(coeff_ref, x)

    # Loop 1: a positive one-parameter form, fitted three mathematically distinct ways.
    fit_l2_1 = least_squares(
        lambda p: exp_ansatz(p, x) - psi_ref,
        x0=np.array([0.8]),
        bounds=(np.array([0.0]), np.array([5.0])),
    ).x
    fit_log_1 = least_squares(
        lambda p: np.log(exp_ansatz(p, x)) - np.log(psi_ref),
        x0=np.array([0.8]),
        bounds=(np.array([0.0]), np.array([5.0])),
    ).x
    fit_energy_1 = np.array(
        [
            minimize_scalar(
                lambda b: rayleigh_from_samples(*exp_derivatives(np.array([b]), x)[:2], x),
                bounds=(0.0, 5.0),
                method="bounded",
                options={"xatol": 1e-13},
            ).x
        ]
    )

    # Loop 2: add the next symmetry-allowed harmonic in log(psi).
    fit_l2_2 = least_squares(
        lambda p: exp_ansatz(p, x) - psi_ref,
        x0=np.array([fit_l2_1[0], 0.0]),
        bounds=(np.array([0.0, -2.0]), np.array([5.0, 2.0])),
        xtol=1e-14,
        ftol=1e-14,
        gtol=1e-14,
    ).x
    fit_log_2 = least_squares(
        lambda p: np.log(exp_ansatz(p, x)) - np.log(psi_ref),
        x0=np.array([fit_log_1[0], 0.0]),
        bounds=(np.array([0.0, -2.0]), np.array([5.0, 2.0])),
        xtol=1e-14,
        ftol=1e-14,
        gtol=1e-14,
    ).x

    def exp2_energy(p: NDArray[np.float64]) -> float:
        psi, derivative, _ = exp_derivatives(p, x)
        return rayleigh_from_samples(psi, derivative, x)

    fit_energy_2 = minimize(
        exp2_energy,
        x0=fit_l2_2,
        method="Nelder-Mead",
        options={"xatol": 1e-12, "fatol": 1e-14, "maxiter": 2000},
    ).x

    # Loop 3: variational Fourier-Ritz forms, for comparison and final selection.
    lambda_3, coeff_3 = ground_state(3)
    lambda_4, coeff_4 = ground_state(4)
    assert abs(lambda_3 - coeff_3 @ hamiltonian(3) @ coeff_3) < 1e-12
    assert abs(lambda_4 - coeff_4 @ hamiltonian(4) @ coeff_4) < 1e-12

    metrics = [
        exp_metrics("exp1_L2", fit_l2_1, x, psi_ref, lambda_ref),
        exp_metrics("exp1_log", fit_log_1, x, psi_ref, lambda_ref),
        exp_metrics("exp1_energy", fit_energy_1, x, psi_ref, lambda_ref),
        exp_metrics("exp2_L2", fit_l2_2, x, psi_ref, lambda_ref),
        exp_metrics("exp2_log", fit_log_2, x, psi_ref, lambda_ref),
        exp_metrics("exp2_energy", fit_energy_2, x, psi_ref, lambda_ref),
        series_metrics("ritz_3term", coeff_3, x, psi_ref, lambda_ref),
        series_metrics("ritz_4term", coeff_4, x, psi_ref, lambda_ref),
    ]

    with (ROOT / "candidate_metrics.csv").open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(Metrics.__dataclass_fields__))
        writer.writeheader()
        writer.writerows(vars(item) for item in metrics)

    # Spectral and grid convergence constitute sensitivity/robustness checks.
    with (ROOT / "convergence.csv").open("w", newline="") as handle:
        writer = csv.writer(handle)
        writer.writerow(("n_modes", "eigenvalue", "abs_error_vs_mathieu_a"))
        for modes in (3, 4, 5, 6, 8, 10, 20, 40, 80):
            value, _ = ground_state(modes)
            writer.writerow((modes, f"{value:.16g}", f"{abs(value - lambda_ref):.6g}"))

    with (ROOT / "fit_sensitivity.csv").open("w", newline="") as handle:
        writer = csv.writer(handle)
        writer.writerow(("n_grid", "objective", "b", "c"))
        for grid_size in (512, 2048, 8192, 32768):
            xg = 2.0 * np.pi * np.arange(grid_size) / grid_size
            refg = evaluate_series(coeff_ref, xg)
            fits = {
                "wavefunction_L2": least_squares(
                    lambda p, sample_x=xg, sample_ref=refg: exp_ansatz(p, sample_x)
                    - sample_ref,
                    x0=fit_l2_2,
                    bounds=(np.array([0.0, -2.0]), np.array([5.0, 2.0])),
                ).x,
                "log_wavefunction_L2": least_squares(
                    lambda p, sample_x=xg, sample_ref=refg: np.log(exp_ansatz(p, sample_x))
                    - np.log(sample_ref),
                    x0=fit_log_2,
                    bounds=(np.array([0.0, -2.0]), np.array([5.0, 2.0])),
                ).x,
                "Rayleigh_energy": minimize(
                    lambda p, sample_x=xg: rayleigh_from_samples(
                        *exp_derivatives(p, sample_x)[:2], sample_x
                    ),
                    x0=fit_energy_2,
                    method="Nelder-Mead",
                    options={"xatol": 1e-11, "fatol": 1e-13},
                ).x,
            }
            for objective, fitted in fits.items():
                writer.writerow((grid_size, objective, f"{fitted[0]:.12g}", f"{fitted[1]:.12g}"))

    # Profile table is useful for independent spot checks.
    spot_x = np.linspace(0.0, np.pi, 17)
    spot_ref = evaluate_series(coeff_ref, spot_x)
    spot_fit = evaluate_series(coeff_4, spot_x)
    np.savetxt(
        ROOT / "profile_samples.csv",
        np.column_stack((spot_x, spot_ref, spot_fit, spot_fit - spot_ref)),
        delimiter=",",
        header="x,psi_reference,psi_ritz_4term,error",
        comments="",
    )

    # Required parity plot: put the ansatz and all coefficient values on the plot.
    fit4 = evaluate_series(coeff_4, x)
    fig, ax = plt.subplots(figsize=(6.4, 5.4))
    ax.plot(psi_ref[::16], fit4[::16], color="#1769aa", lw=1.8)
    bounds = (float(psi_ref.min()), float(psi_ref.max()))
    ax.plot(bounds, bounds, "k--", lw=1.0, label="ideal")
    formula = r"$\psi=d_0+\sqrt{2}\sum_{n=1}^3d_n\cos(2nx)$" + "\n"
    formula += ", ".join(f"d{i}={v:.9g}" for i, v in enumerate(coeff_4))
    ax.text(0.03, 0.97, formula, transform=ax.transAxes, va="top", fontsize=8.5)
    ax.set(xlabel=r"reference $\psi$", ylabel=r"4-term ansatz $\psi$", title="Parity plot")
    ax.legend(loc="lower right")
    fig.tight_layout()
    fig.savefig(ROOT / "parity_ritz4.png", dpi=180)
    plt.close(fig)

    # Spatial error and PDE residual expose where the approximation is weakest.
    n = np.arange(4)
    second4 = evaluate_series(coeff_4 * (-(2.0 * n) ** 2), x)
    residual4 = -second4 + POTENTIAL_AMPLITUDE * np.cos(2.0 * x) * fit4 - lambda_4 * fit4
    fig, axes = plt.subplots(2, 1, figsize=(7.2, 6.0), sharex=True)
    axes[0].plot(x, fit4 - psi_ref, color="#b23a48")
    axes[0].set_ylabel(r"$\psi_{ansatz}-\psi_{ref}$")
    axes[0].grid(alpha=0.25)
    axes[1].plot(x, residual4, color="#5c4d9d")
    axes[1].set(xlabel="$x$", ylabel="PDE residual")
    axes[1].grid(alpha=0.25)
    fig.tight_layout()
    fig.savefig(ROOT / "error_residual_ritz4.png", dpi=180)
    plt.close(fig)

    print(f"reference eigenvalue mathieu_a(0, 2.5): {lambda_ref:.15g}")
    print(f"20-mode spectral eigenvalue: {lambda_spectral:.15g}")
    print("reference RMS norm:", np.sqrt(np.mean(psi_ref**2)))
    print("reference coefficients:", coeff_ref[:8])
    print("reference raw cosine coefficients:", coeff_ref[:8] * np.r_[1.0, np.sqrt(2.0) * np.ones(7)])
    print("4-term raw cosine coefficients:", coeff_4 * np.r_[1.0, np.sqrt(2.0) * np.ones(3)])
    for item in metrics:
        print(item)


if __name__ == "__main__":
    main()
