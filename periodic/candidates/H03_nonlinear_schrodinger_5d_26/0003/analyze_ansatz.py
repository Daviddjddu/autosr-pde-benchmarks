"""Reproducible diagnostics for the 5-D periodic nonlinear eigenproblem.

The script compares three successive trial-function revisions on deterministic
Sobol collocation points.  It also verifies normalization analytically using
the modified Bessel function identity for a periodic exponential.
"""

from __future__ import annotations

import csv
import platform
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import scipy
from scipy.optimize import least_squares
from scipy.special import i0
from scipy.stats import qmc

OUT = Path(__file__).resolve().parent
D = 5
C = 1.104085531496
N_POWER = 16  # 65,536 deterministic, space-filling periodic collocation points


def potential(x: np.ndarray) -> np.ndarray:
    """Potential V(x) from the problem statement."""
    cosine_sum = np.cos(x).sum(axis=1)
    sine_sq_sum = np.sin(x) ** 2
    return (
        -np.exp(2.0 * cosine_sum / D) / C**2
        + sine_sq_sum.sum(axis=1) / D**2
        - cosine_sum / D
        - 3.0
    )


def normalized_amplitude(alpha: float) -> float:
    """A(alpha) such that A exp(alpha sum_i cos x_i) has mean square one."""
    return i0(2.0 * alpha) ** (-D / 2.0)


def exponential_quotient(x: np.ndarray, alpha: float, amplitude: float) -> np.ndarray:
    """(-Delta psi + psi**3 + V psi) / psi for psi=A exp(alpha sum cos)."""
    cosine_sum = np.cos(x).sum(axis=1)
    sine_sq_sum = (np.sin(x) ** 2).sum(axis=1)
    psi_sq = amplitude**2 * np.exp(2.0 * alpha * cosine_sum)
    kinetic_over_psi = alpha * cosine_sum - alpha**2 * sine_sq_sum
    return kinetic_over_psi + psi_sq + potential(x)


def rms(values: np.ndarray) -> float:
    return float(np.sqrt(np.mean(values**2)))


def main() -> None:
    sampler = qmc.Sobol(d=D, scramble=False, seed=0)
    x = sampler.random_base2(N_POWER) * (2.0 * np.pi)
    v = potential(x)

    # Revision 1: the normalized constant trial state psi=1.
    constant_q = 1.0 + v
    constant_lambda = float(np.mean(constant_q))
    constant_residual = constant_q - constant_lambda

    # Revision 2: normalized separable exponential.  The fit is one shape
    # parameter plus lambda; normalization is imposed exactly for every alpha.
    def normalized_residual(params: np.ndarray) -> np.ndarray:
        alpha, lam = params
        return exponential_quotient(x, alpha, normalized_amplitude(alpha)) - lam

    ls_linear = least_squares(
        normalized_residual,
        x0=np.array([0.15, -3.0]),
        method="trf",
        xtol=1e-14,
        ftol=1e-14,
        gtol=1e-14,
        max_nfev=2000,
    )
    alpha_fit, lambda_fit = map(float, ls_linear.x)
    amp_fit = normalized_amplitude(alpha_fit)
    fit_residual = normalized_residual(ls_linear.x)

    # Same mathematical trial family, but robust loss.  Agreement tests that
    # no small collocation subset controls the result.
    ls_robust = least_squares(
        normalized_residual,
        x0=np.array([0.31, -2.9]),
        method="trf",
        loss="soft_l1",
        f_scale=1e-7,
        xtol=1e-14,
        ftol=1e-14,
        gtol=1e-14,
        max_nfev=2000,
    )
    alpha_robust, lambda_robust = map(float, ls_robust.x)

    # Revision 3: cancellation dictates alpha=1/d and A=1/c.  lambda=-3.
    alpha_exact = 1.0 / D
    amp_exact = 1.0 / C
    lambda_exact = -3.0
    exact_q = exponential_quotient(x, alpha_exact, amp_exact)
    exact_residual = exact_q - lambda_exact

    # Integral identity: mean(exp(2 alpha sum cos))=I0(2 alpha)^d.
    normalization_exact = amp_exact**2 * i0(2.0 / D) ** D
    c_from_normalization = i0(2.0 / D) ** (D / 2.0)

    # Sensitivity around the analytic alpha. Lambda is profiled as mean(q).
    alpha_grid = np.linspace(0.12, 0.28, 161)
    profile_rms = []
    for alpha in alpha_grid:
        q_val = exponential_quotient(x, alpha, normalized_amplitude(alpha))
        profile_rms.append(rms(q_val - np.mean(q_val)))
    profile_rms = np.asarray(profile_rms)

    rows = [
        {
            "revision": "1 constant normalized psi=1",
            "alpha": 0.0,
            "amplitude": 1.0,
            "lambda": constant_lambda,
            "rms_pde_residual": rms(constant_residual),
            "max_abs_pde_residual": float(np.max(np.abs(constant_residual))),
        },
        {
            "revision": "2 normalized exponential least-squares",
            "alpha": alpha_fit,
            "amplitude": amp_fit,
            "lambda": lambda_fit,
            "rms_pde_residual": rms(fit_residual),
            "max_abs_pde_residual": float(np.max(np.abs(fit_residual))),
        },
        {
            "revision": "2 normalized exponential robust soft_l1",
            "alpha": alpha_robust,
            "amplitude": normalized_amplitude(alpha_robust),
            "lambda": lambda_robust,
            "rms_pde_residual": rms(normalized_residual(ls_robust.x)),
            "max_abs_pde_residual": float(np.max(np.abs(normalized_residual(ls_robust.x)))),
        },
        {
            "revision": "3 analytic cancellation",
            "alpha": alpha_exact,
            "amplitude": amp_exact,
            "lambda": lambda_exact,
            "rms_pde_residual": rms(exact_residual),
            "max_abs_pde_residual": float(np.max(np.abs(exact_residual))),
        },
    ]
    with (OUT / "fit_summary.csv").open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)

    with (OUT / "normalization_check.csv").open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=["quantity", "value"])
        writer.writeheader()
        writer.writerows(
            [
                {"quantity": "given_c", "value": C},
                {"quantity": "I0(2/d)^(d/2)", "value": c_from_normalization},
                {"quantity": "given_c_minus_identity", "value": C - c_from_normalization},
                {"quantity": "mean_psi_squared_analytic", "value": normalization_exact},
            ]
        )

    with (OUT / "environment.txt").open("w") as handle:
        handle.write(f"python={sys.version}\nplatform={platform.platform()}\n")
        handle.write(f"numpy={np.__version__}\nscipy={scipy.__version__}\nmatplotlib={matplotlib.__version__}\n")
        handle.write("Sobol_seed=0; scramble=False; n_points=65536\n")

    fig, axes = plt.subplots(1, 2, figsize=(11, 4.2))
    axes[0].semilogy(alpha_grid, profile_rms, color="#286fb4", lw=2)
    axes[0].axvline(alpha_exact, color="#c0392b", ls="--", label=r"analytic $\alpha=1/d=0.2$")
    axes[0].set(xlabel=r"exponent $\alpha$", ylabel="profiled RMS PDE residual", title="Normalized exponential sensitivity")
    axes[0].legend(fontsize=8)
    bins = np.linspace(-1e-11, 1e-11, 51)
    axes[1].hist(exact_residual, bins=bins, color="#2a9d8f")
    axes[1].set(xlabel=r"$(-\Delta\psi+\psi^3+V\psi)-\lambda\psi$ divided by $\psi$", ylabel="count", title="Analytic ansatz residual")
    axes[1].ticklabel_format(axis="x", style="sci", scilimits=(0, 0))
    fig.suptitle(r"Final ansatz: $\psi=c^{-1}\exp(d^{-1}\sum_i\cos x_i),\ \lambda=-3$", fontsize=11)
    fig.tight_layout()
    fig.savefig(OUT / "diagnostics.png", dpi=180)

    print("fit summary")
    for row in rows:
        print(row)
    print("normalization", normalization_exact, "c identity difference", C - c_from_normalization)


if __name__ == "__main__":
    main()
