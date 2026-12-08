"""Fit and diagnose exponential ansatzes for the 10D nonlinear eigenproblem."""

from __future__ import annotations

import csv
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from numpy.typing import NDArray
from scipy.optimize import least_squares
from scipy.special import i0
from scipy.stats import qmc

D = 10
C_GIVEN = 1.0511402766738
ROOT = Path(__file__).resolve().parent
N_TRAIN = 2**13
N_TEST = 2**16
SEED = 20261026


def sample_angles(n: int, seed: int) -> NDArray[np.float64]:
    """Return a reproducible Sobol sample on [0, 2 pi]^D."""
    exponent = int(np.log2(n))
    if 2**exponent != n:
        raise ValueError("Sobol sample size must be a power of two")
    sampler = qmc.Sobol(d=D, scramble=True, seed=seed)
    return 2 * np.pi * sampler.random_base2(exponent)


def summaries(x: NDArray[np.float64]) -> tuple[NDArray[np.float64], NDArray[np.float64]]:
    """Return C=sum(cos x_i) and Q=sum(sin^2 x_i)."""
    return np.cos(x).sum(axis=1), np.square(np.sin(x)).sum(axis=1)


def normalized_amplitude(a: float) -> float:
    """Amplitude imposing the required mean-square normalization exactly."""
    return float(i0(2 * a) ** (-D / 2))


def quotient_residual(
    cosine_sum: NDArray[np.float64],
    sine_square_sum: NDArray[np.float64],
    a: float,
    amplitude: float,
    eigenvalue: float,
) -> NDArray[np.float64]:
    """Compute (-Delta psi + psi^3 + V psi)/psi - eigenvalue."""
    return (
        (a - 1 / D) * cosine_sum
        + (1 / D**2 - a**2) * sine_square_sum
        + amplitude**2 * np.exp(2 * a * cosine_sum)
        - np.exp(2 * cosine_sum / D) / C_GIVEN**2
        - 3
        - eigenvalue
    )


def raw_residual(
    cosine_sum: NDArray[np.float64],
    sine_square_sum: NDArray[np.float64],
    a: float,
    amplitude: float,
    eigenvalue: float,
) -> NDArray[np.float64]:
    """Compute the undivided PDE residual."""
    psi = amplitude * np.exp(a * cosine_sum)
    return psi * quotient_residual(
        cosine_sum, sine_square_sum, a, amplitude, eigenvalue
    )


def fit_candidates(
    c_train: NDArray[np.float64], q_train: NDArray[np.float64]
) -> list[dict[str, float | str]]:
    """Fit the staged candidate formulations."""

    # Loop 1: all exponential parameters free, with normalization as a penalty.
    def loop1_residual(theta: NDArray[np.float64]) -> NDArray[np.float64]:
        log_amplitude, a, eigenvalue = theta
        amplitude = np.exp(log_amplitude)
        pde = raw_residual(c_train, q_train, a, amplitude, eigenvalue)
        mean_square = amplitude**2 * i0(2 * a) ** D
        # Replicate the scalar condition so it has comparable influence to the PDE.
        normalization = np.full(pde.size, mean_square - 1)
        return np.concatenate((pde, normalization))

    fit1 = least_squares(
        loop1_residual,
        x0=np.array([np.log(0.8), 0.07, -2.7]),
        method="trf",
        xtol=1e-14,
        ftol=1e-14,
        gtol=1e-14,
        max_nfev=2000,
    )
    amp1 = float(np.exp(fit1.x[0]))

    # Loop 2: impose normalization exactly and fit the raw PDE residual.
    def loop2_residual(theta: NDArray[np.float64]) -> NDArray[np.float64]:
        a, eigenvalue = theta
        return raw_residual(
            c_train, q_train, a, normalized_amplitude(a), eigenvalue
        )

    fit2 = least_squares(
        loop2_residual,
        x0=np.array([0.06, -2.8]),
        method="trf",
        xtol=1e-14,
        ftol=1e-14,
        gtol=1e-14,
        max_nfev=2000,
    )
    amp2 = normalized_amplitude(float(fit2.x[0]))

    # Loop 3: retain exact normalization but fit the divided equation robustly.
    def loop3_residual(theta: NDArray[np.float64]) -> NDArray[np.float64]:
        a, eigenvalue = theta
        return quotient_residual(
            c_train, q_train, a, normalized_amplitude(a), eigenvalue
        )

    fit3 = least_squares(
        loop3_residual,
        x0=np.array([0.14, -3.2]),
        loss="soft_l1",
        f_scale=0.01,
        method="trf",
        xtol=1e-14,
        ftol=1e-14,
        gtol=1e-14,
        max_nfev=2000,
    )
    amp3 = normalized_amplitude(float(fit3.x[0]))

    exact_amp = 1 / C_GIVEN
    return [
        {
            "candidate": "loop1_free_raw_plus_norm",
            "a": float(fit1.x[1]),
            "amplitude": amp1,
            "lambda": float(fit1.x[2]),
            "nfev": float(fit1.nfev),
        },
        {
            "candidate": "loop2_normalized_raw",
            "a": float(fit2.x[0]),
            "amplitude": amp2,
            "lambda": float(fit2.x[1]),
            "nfev": float(fit2.nfev),
        },
        {
            "candidate": "loop3_normalized_quotient_robust",
            "a": float(fit3.x[0]),
            "amplitude": amp3,
            "lambda": float(fit3.x[1]),
            "nfev": float(fit3.nfev),
        },
        {
            "candidate": "exact_specialization",
            "a": 1 / D,
            "amplitude": exact_amp,
            "lambda": -3.0,
            "nfev": 0.0,
        },
    ]


def add_diagnostics(
    candidates: list[dict[str, float | str]],
    c_test: NDArray[np.float64],
    q_test: NDArray[np.float64],
) -> None:
    """Add held-out residual and normalization diagnostics in-place."""
    for row in candidates:
        a = float(row["a"])
        amplitude = float(row["amplitude"])
        eigenvalue = float(row["lambda"])
        quotient = quotient_residual(
            c_test, q_test, a, amplitude, eigenvalue
        )
        raw = raw_residual(c_test, q_test, a, amplitude, eigenvalue)
        row["raw_rmse"] = float(np.sqrt(np.mean(raw**2)))
        row["raw_max_abs"] = float(np.max(np.abs(raw)))
        row["quotient_rmse"] = float(np.sqrt(np.mean(quotient**2)))
        row["quotient_max_abs"] = float(np.max(np.abs(quotient)))
        row["normalization_error"] = float(
            amplitude**2 * i0(2 * a) ** D - 1
        )


def save_results(candidates: list[dict[str, float | str]]) -> None:
    """Save the candidate comparison table."""
    with (ROOT / "fit_results.csv").open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(candidates[0]))
        writer.writeheader()
        writer.writerows(candidates)


def make_plots(
    candidates: list[dict[str, float | str]],
    c_test: NDArray[np.float64],
    q_test: NDArray[np.float64],
) -> None:
    """Save residual and objective-profile diagnostics."""
    exact = candidates[-1]
    residual = quotient_residual(
        c_test,
        q_test,
        float(exact["a"]),
        float(exact["amplitude"]),
        float(exact["lambda"]),
    )

    fig, axes = plt.subplots(1, 2, figsize=(11, 4.2))
    axes[0].scatter(c_test[::16], residual[::16], s=5, alpha=0.45)
    axes[0].axhline(0, color="black", lw=0.8)
    axes[0].set_xlabel(r"$C=\sum_i\cos x_i$")
    axes[0].set_ylabel(r"quotient residual")
    axes[0].set_title(
        r"Exact ansatz: $\psi=c^{-1}e^{C/10}$, $\lambda=-3$"
        + "\n"
        + f"c={C_GIVEN:.13f}"
    )

    a_grid = np.linspace(0.06, 0.14, 321)
    raw_rms = []
    quotient_rms = []
    for a in a_grid:
        amplitude = normalized_amplitude(float(a))
        # For each a, eliminate lambda as the mean quotient. This is exact for
        # the quotient objective and a useful common profile for conditioning.
        q_at_zero_lambda = quotient_residual(c_test, q_test, a, amplitude, 0)
        eigenvalue = float(np.mean(q_at_zero_lambda))
        quotient = q_at_zero_lambda - eigenvalue
        raw = raw_residual(c_test, q_test, a, amplitude, eigenvalue)
        raw_rms.append(np.sqrt(np.mean(raw**2)))
        quotient_rms.append(np.sqrt(np.mean(quotient**2)))
    axes[1].semilogy(a_grid, raw_rms, label="raw PDE RMS")
    axes[1].semilogy(a_grid, quotient_rms, label="quotient RMS")
    axes[1].axvline(0.1, color="black", ls="--", lw=0.9, label="a=1/d")
    axes[1].set_xlabel(r"exponential coefficient $a$")
    axes[1].set_ylabel("profile RMS")
    axes[1].set_title("Sensitivity with normalization imposed")
    axes[1].legend()
    fig.tight_layout()
    fig.savefig(ROOT / "residual_and_sensitivity.png", dpi=180)
    plt.close(fig)

    labels = [str(row["candidate"]).replace("_", "\n") for row in candidates]
    errors = [max(float(row["quotient_rmse"]), 1e-18) for row in candidates]
    fig, ax = plt.subplots(figsize=(9, 4.8))
    colors = ["#6baed6", "#4292c6", "#2171b5", "#084594"]
    ax.bar(np.arange(len(labels)), errors, color=colors)
    ax.set_yscale("log")
    ax.set_xticks(np.arange(len(labels)), labels, fontsize=8)
    ax.set_ylabel("held-out quotient RMSE")
    ax.set_title("Three refinement loops and exact specialization")
    fig.tight_layout()
    fig.savefig(ROOT / "candidate_comparison.png", dpi=180)
    plt.close(fig)


def main() -> None:
    """Run all fits and save reproducible diagnostics."""
    train = sample_angles(N_TRAIN, SEED)
    test = sample_angles(N_TEST, SEED + 1)
    c_train, q_train = summaries(train)
    c_test, q_test = summaries(test)
    candidates = fit_candidates(c_train, q_train)
    add_diagnostics(candidates, c_test, q_test)
    save_results(candidates)
    make_plots(candidates, c_test, q_test)

    exact_c = float(i0(2 / D) ** (D / 2))
    print(f"normalization-derived c = {exact_c:.16g}")
    print(f"given c                 = {C_GIVEN:.16g}")
    print(f"difference              = {C_GIVEN - exact_c:.3e}")
    for row in candidates:
        print(row)


if __name__ == "__main__":
    main()
