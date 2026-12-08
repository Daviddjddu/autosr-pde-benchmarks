"""Evaluate three ansatz iterations for the 5D periodic FP ground state.

The script uses deterministic Sobol points for residual diagnostics and an
independent Bessel-series calculation for the normalization constant.
"""

from __future__ import annotations

import csv
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from scipy.optimize import least_squares, minimize_scalar
from scipy.special import iv, j0
from scipy.stats import qmc

OUT = Path(__file__).resolve().parent
COEFFICIENTS = np.array([1.0, 0.8, 0.6, 0.4, 0.2])
DIMENSION = len(COEFFICIENTS)
SEED = 20261026
SOBOL_POWER = 17


def fields(x: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Return V, |grad V|^2, and Laplacian(V) at points x."""
    q = np.cos(x) @ COEFFICIENTS
    grad_q_sq = np.sum((COEFFICIENTS * np.sin(x)) ** 2, axis=1)
    v = np.sin(q)
    grad_v_sq = np.cos(q) ** 2 * grad_q_sq
    lap_v = -np.sin(q) * grad_q_sq - q * np.cos(q)
    return v, grad_v_sq, lap_v


def local_operator_ratio(
    v: np.ndarray,
    grad_v_sq: np.ndarray,
    lap_v: np.ndarray,
    a: float,
    b: float = 0.0,
) -> np.ndarray:
    """Compute L psi / psi for psi=exp(-a V-b V^2)."""
    g_prime = -a - 2.0 * b * v
    g_second = -2.0 * b
    return -(g_second + g_prime**2 + g_prime) * grad_v_sq - (g_prime + 1.0) * lap_v


def relative_pde_residual(
    v: np.ndarray,
    grad_v_sq: np.ndarray,
    lap_v: np.ndarray,
    a: float,
    b: float = 0.0,
) -> tuple[float, float, float]:
    """Return best lambda, relative L2 residual, and max local residual."""
    psi = np.exp(-a * v - b * v**2)
    ratio = local_operator_ratio(v, grad_v_sq, lap_v, a, b)
    weights = psi**2
    eigenvalue = float(np.sum(weights * ratio) / np.sum(weights))
    relative = float(
        np.sqrt(np.mean(weights * (ratio - eigenvalue) ** 2) / np.mean(weights))
    )
    max_local = float(np.max(np.abs(ratio - eigenvalue)))
    return eigenvalue, relative, max_local


def normalization_series(max_n: int) -> float:
    """Return E[exp(-2 V)] via its Fourier/Bessel expansion."""
    # exp(-2 sin q) = sum_n I_n(2) exp(i*n*pi/2) exp(i*n*q),
    # and E[exp(i*n*q)] = product_i J_0(n*c_i).
    total = float(iv(0, 2.0))
    for n in range(1, max_n + 1):
        product = float(np.prod(j0(n * COEFFICIENTS)))
        total += 2.0 * float(iv(n, 2.0)) * np.cos(n * np.pi / 2.0) * product
    return total


def main() -> None:
    sampler = qmc.Sobol(d=DIMENSION, scramble=True, seed=SEED)
    x = 2.0 * np.pi * sampler.random_base2(SOBOL_POWER)
    v, grad_v_sq, lap_v = fields(x)

    # Iteration 1: the simplest periodic positive trial, psi=1.
    baseline = relative_pde_residual(v, grad_v_sq, lap_v, a=0.0)

    # Iteration 2: fit psi=exp(-a V) in the direct PDE residual objective.
    scalar_fit = minimize_scalar(
        lambda a: relative_pde_residual(v, grad_v_sq, lap_v, a)[1] ** 2,
        bounds=(-0.5, 2.5),
        method="bounded",
        options={"xatol": 1e-14},
    )
    a_fit = float(scalar_fit.x)
    exponential = relative_pde_residual(v, grad_v_sq, lap_v, a_fit)

    # An alternative zero-flux fit minimizes grad(log psi)+grad(V).
    # Its squared residual is (1-a)^2 E[|grad V|^2].
    flux_fit = minimize_scalar(
        lambda a: (1.0 - a) ** 2 * float(np.mean(grad_v_sq)),
        bounds=(-0.5, 2.5),
        method="bounded",
        options={"xatol": 1e-14},
    )

    # Iteration 3: allow an additional V^2 term and fit pointwise Lpsi/psi.
    # Lambda is fitted simultaneously to avoid assuming it is zero.
    def residual_vector(theta: np.ndarray) -> np.ndarray:
        a, b, eigenvalue = theta
        return local_operator_ratio(v, grad_v_sq, lap_v, a, b) - eigenvalue

    expanded_fit = least_squares(
        residual_vector,
        x0=np.array([0.7, 0.1, 0.05]),
        xtol=1e-14,
        ftol=1e-14,
        gtol=1e-14,
        max_nfev=300,
    )
    a_expanded, b_expanded, lambda_expanded = expanded_fit.x
    expanded = relative_pde_residual(
        v, grad_v_sq, lap_v, float(a_expanded), float(b_expanded)
    )

    # Independent normalization calculations.
    truncations = np.arange(0, 21)
    norm_means = np.array([normalization_series(int(n)) for n in truncations])
    mean_exp_minus_2v = float(norm_means[-1])
    normalization = mean_exp_minus_2v**-0.5
    qmc_mean = float(np.mean(np.exp(-2.0 * v)))
    qmc_normalization = qmc_mean**-0.5

    rows = [
        ("1: constant", 0.0, 0.0, *baseline),
        ("2: exp(-aV), PDE fit", a_fit, 0.0, *exponential),
        (
            "2b: exp(-aV), flux fit",
            float(flux_fit.x),
            0.0,
            *relative_pde_residual(v, grad_v_sq, lap_v, float(flux_fit.x)),
        ),
        (
            "3: exp(-aV-bV^2)",
            float(a_expanded),
            float(b_expanded),
            float(lambda_expanded),
            expanded[1],
            expanded[2],
        ),
        ("exact", 1.0, 0.0, *relative_pde_residual(v, grad_v_sq, lap_v, 1.0)),
    ]
    with (OUT / "iteration_metrics.csv").open(
        "w", newline="", encoding="utf-8"
    ) as handle:
        writer = csv.writer(handle)
        writer.writerow(
            [
                "ansatz",
                "a",
                "b",
                "lambda",
                "relative_L2_residual",
                "max_local_residual",
            ]
        )
        writer.writerows(rows)

    with (OUT / "normalization_convergence.csv").open(
        "w", newline="", encoding="utf-8"
    ) as handle:
        writer = csv.writer(handle)
        writer.writerow(["max_fourier_mode", "mean_exp_minus_2V", "normalization_C"])
        for n, mean_value in zip(truncations, norm_means, strict=True):
            writer.writerow([n, mean_value, mean_value**-0.5])

    a_grid = np.linspace(-0.25, 2.25, 251)
    residual_grid = np.array(
        [relative_pde_residual(v, grad_v_sq, lap_v, a)[1] for a in a_grid]
    )
    fig, axes = plt.subplots(1, 2, figsize=(10.5, 4.2))
    axes[0].semilogy(a_grid, np.maximum(residual_grid, 1e-16))
    axes[0].axvline(1.0, color="black", linestyle="--", linewidth=1)
    axes[0].set(xlabel="a", ylabel="relative PDE residual", title="psi=exp(-a V)")
    axes[0].grid(alpha=0.25)
    error = np.abs(norm_means - norm_means[-1])
    axes[1].semilogy(truncations, np.maximum(error, 1e-17), marker="o")
    axes[1].set(
        xlabel="maximum Fourier mode",
        ylabel="absolute truncation error",
        title="Normalization-series convergence",
    )
    axes[1].grid(alpha=0.25)
    fig.tight_layout()
    fig.savefig(OUT / "ansatz_diagnostics.png", dpi=180)
    plt.close(fig)

    print(f"Sobol points: {len(x)} (seed={SEED})")
    print(f"PDE fitted a: {a_fit:.16g}")
    print(f"Flux fitted a: {float(flux_fit.x):.16g}")
    print(
        "Expanded fit (a,b,lambda): "
        f"({a_expanded:.16g}, {b_expanded:.16g}, {lambda_expanded:.16g})"
    )
    print(f"Series mean exp(-2V): {mean_exp_minus_2v:.16g}")
    print(f"Series normalization C: {normalization:.16g}")
    print(f"QMC mean exp(-2V): {qmc_mean:.16g}")
    print(f"QMC normalization C: {qmc_normalization:.16g}")


if __name__ == "__main__":
    main()
