"""Reproducible diagnostics for the 10D periodic Fokker--Planck ansatz."""

from __future__ import annotations

import csv
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from scipy.optimize import least_squares, minimize_scalar
from scipy.special import iv, j0
from scipy.stats import qmc

OUT = Path(__file__).resolve().parent
C = np.array([0.1, 0.3, 0.2, 0.5, 0.2, 0.1, 0.3, 0.4, 0.2, 0.2])
DIM = len(C)
SEED = 20261026


def fields(x: np.ndarray) -> tuple[np.ndarray, ...]:
    """Return S, V, |grad V|^2, Delta V, and -Delta V at sample points."""
    s = np.cos(x) @ C
    q = np.square(np.sin(x)) @ np.square(C)
    v = np.sin(s)
    grad_v_sq = np.square(np.cos(s)) * q
    lap_v = -s * np.cos(s) - q * np.sin(s)
    return s, v, grad_v_sq, lap_v, -lap_v


def relative_operator(
    beta: float, grad_v_sq: np.ndarray, lap_v: np.ndarray
) -> np.ndarray:
    """Compute L exp(-beta V) / exp(-beta V) analytically."""
    return (beta - 1.0) * (lap_v - beta * grad_v_sq)


def normalization_series(max_m: int) -> tuple[float, np.ndarray]:
    """Return Z=E[exp(-2 sin(S))] and individual even Fourier terms."""
    m = np.arange(1, max_m + 1)
    n = 2 * m
    products = np.prod(j0(n[:, None] * C[None, :]), axis=1)
    terms = 2.0 * np.power(-1.0, m) * iv(n, 2.0) * products
    return float(iv(0, 2.0) + terms.sum()), terms


def finite_difference_residual(
    x: np.ndarray, amplitude: float, step: float
) -> np.ndarray:
    """Evaluate L psi with central differences, independently of the residual formula."""
    _, v0, _, _, _ = fields(x)
    psi0 = amplitude * np.exp(-v0)
    residual = np.zeros(len(x))
    for axis in range(DIM):
        xp = x.copy()
        xm = x.copy()
        xp[:, axis] += step
        xm[:, axis] -= step
        sp, vp, _, _, _ = fields(xp)
        sm, vm, _, _, _ = fields(xm)
        psi_p = amplitude * np.exp(-vp)
        psi_m = amplitude * np.exp(-vm)
        flux_p = -C[axis] * np.sin(xp[:, axis]) * np.cos(sp) * psi_p
        flux_m = -C[axis] * np.sin(xm[:, axis]) * np.cos(sm) * psi_m
        residual -= (psi_p - 2.0 * psi0 + psi_m) / step**2
        residual -= (flux_p - flux_m) / (2.0 * step)
    return residual


def rmse(a: np.ndarray) -> float:
    return float(np.sqrt(np.mean(np.square(a))))


def main() -> None:
    # A fixed Sobol design makes high-dimensional diagnostics deterministic.
    sampler = qmc.Sobol(d=DIM, scramble=True, seed=SEED)
    x = 2.0 * np.pi * sampler.random_base2(m=18)
    _, v, grad_v_sq, lap_v, constant_residual = fields(x)

    # Iteration 1: constant ansatz. Its best scalar eigenvalue is the mean L1.
    lambda_constant = float(np.mean(constant_residual))
    constant_centered = constant_residual - lambda_constant

    # Iteration 2: Boltzmann family exp(-beta V), with three fitting formulations.
    def objective_raw(beta: float) -> float:
        psi = np.exp(-beta * v)
        residual = psi * relative_operator(beta, grad_v_sq, lap_v)
        return float(np.mean(np.square(residual)))

    def objective_relative(beta: float) -> float:
        return float(np.mean(np.square(relative_operator(beta, grad_v_sq, lap_v))))

    opt_raw = minimize_scalar(objective_raw, bounds=(0.05, 1.8), method="bounded")
    opt_relative = minimize_scalar(
        objective_relative, bounds=(0.05, 1.8), method="bounded"
    )
    robust = least_squares(
        lambda b: relative_operator(float(b[0]), grad_v_sq, lap_v),
        x0=np.array([0.8]),
        bounds=(0.05, 1.8),
        loss="soft_l1",
        f_scale=0.05,
        xtol=1e-14,
        ftol=1e-14,
        gtol=1e-14,
    )

    beta_grid = np.linspace(0.05, 1.8, 351)
    raw_curve = np.array([objective_raw(beta) ** 0.5 for beta in beta_grid])
    rel_curve = np.array([objective_relative(beta) ** 0.5 for beta in beta_grid])

    # Iteration 3: beta=1 exactly; derive normalization independently by a
    # Fourier--Bessel series and by Sobol quadrature.
    z_series, terms = normalization_series(max_m=30)
    a_series = z_series**-0.5
    weights = np.exp(-2.0 * v)
    z_qmc = float(np.mean(weights))
    # Error estimate from 16 contiguous batches (diagnostic, not iid CI).
    z_batches = weights.reshape(16, -1).mean(axis=1)
    z_qmc_batch_se = float(np.std(z_batches, ddof=1) / np.sqrt(len(z_batches)))
    a_qmc = z_qmc**-0.5
    exact_relative_residual = relative_operator(1.0, grad_v_sq, lap_v)
    fd_steps = np.array([3e-2, 1e-2, 3e-3, 1e-3, 3e-4])
    fd_rmse = np.array(
        [
            rmse(finite_difference_residual(x[:4096], a_series, step))
            for step in fd_steps
        ]
    )

    rows = [
        (
            "constant",
            lambda_constant,
            rmse(constant_centered),
            float(np.max(np.abs(constant_centered))),
        ),
        (
            "exp(-beta V), raw residual",
            float(opt_raw.x),
            objective_raw(float(opt_raw.x)) ** 0.5,
            np.nan,
        ),
        (
            "exp(-beta V), relative residual",
            float(opt_relative.x),
            objective_relative(float(opt_relative.x)) ** 0.5,
            np.nan,
        ),
        (
            "exp(-beta V), robust relative residual",
            float(robust.x[0]),
            rmse(relative_operator(float(robust.x[0]), grad_v_sq, lap_v)),
            np.nan,
        ),
        (
            "exact exp(-V)",
            1.0,
            rmse(exact_relative_residual),
            float(np.max(np.abs(exact_relative_residual))),
        ),
    ]
    with (OUT / "iteration_metrics.csv").open("w", newline="") as handle:
        writer = csv.writer(handle)
        writer.writerow(
            ["ansatz_or_fit", "lambda_or_beta", "residual_rmse", "max_abs_residual"]
        )
        writer.writerows(rows)

    with (OUT / "normalization_diagnostics.csv").open("w", newline="") as handle:
        writer = csv.writer(handle)
        writer.writerow(["quantity", "value"])
        writer.writerows(
            [
                ("sobol_points", len(x)),
                ("Z_fourier_bessel_m30", z_series),
                ("A_fourier_bessel_m30", a_series),
                ("last_abs_series_term", abs(terms[-1])),
                ("Z_sobol", z_qmc),
                ("Z_sobol_batch_se", z_qmc_batch_se),
                ("A_sobol", a_qmc),
                ("normalization_relative_difference", abs(z_qmc - z_series) / z_series),
                ("V_min_sample", float(v.min())),
                ("V_max_sample", float(v.max())),
                ("psi_min_sample", float((a_series * np.exp(-v)).min())),
                ("psi_max_sample", float((a_series * np.exp(-v)).max())),
            ]
        )

    with (OUT / "finite_difference_convergence.csv").open("w", newline="") as handle:
        writer = csv.writer(handle)
        writer.writerow(["central_difference_step", "pde_residual_rmse"])
        writer.writerows(zip(fd_steps, fd_rmse, strict=True))

    fig, axes = plt.subplots(1, 3, figsize=(16.2, 4.2))
    axes[0].semilogy(beta_grid, raw_curve, label=r"raw $\|L\psi\|_2$")
    axes[0].semilogy(beta_grid, rel_curve, label=r"relative $\|L\psi/\psi\|_2$")
    axes[0].axvline(
        1.0, color="black", linestyle="--", linewidth=1, label=r"theory: $\beta=1$"
    )
    axes[0].set(
        xlabel=r"$\beta$", ylabel="sample RMSE", title=r"Candidate $\psi=Ae^{-\beta V}$"
    )
    axes[0].legend()
    axes[0].grid(alpha=0.25)

    abs_terms = np.abs(terms)
    axes[1].semilogy(
        np.arange(1, len(terms) + 1), np.maximum(abs_terms, 1e-300), marker="o", ms=3
    )
    axes[1].set(
        xlabel=r"series index $m$",
        ylabel="absolute contribution",
        title=rf"Normalization: $A={a_series:.12f}$ (30 terms)",
    )
    axes[1].grid(alpha=0.25)

    axes[2].loglog(fd_steps, fd_rmse, marker="o", label="central differences")
    reference = fd_rmse[1] * np.square(fd_steps / fd_steps[1])
    axes[2].loglog(fd_steps, reference, linestyle="--", label=r"$O(h^2)$ reference")
    axes[2].invert_xaxis()
    axes[2].set(
        xlabel=r"step $h$",
        ylabel="PDE residual RMSE",
        title=rf"Independent check: $\psi={a_series:.9f}e^{{-V}}$, $\lambda=0$",
    )
    axes[2].legend()
    axes[2].grid(alpha=0.25)
    fig.tight_layout()
    fig.savefig(OUT / "ansatz_diagnostics.png", dpi=180)
    plt.close(fig)

    print(f"constant lambda fit: {lambda_constant:.16g}")
    print(f"constant centered RMSE: {rmse(constant_centered):.16g}")
    print(
        f"beta raw / relative / robust: {opt_raw.x:.12g}, {opt_relative.x:.12g}, {robust.x[0]:.12g}"
    )
    print(f"Z series: {z_series:.16g}; A series: {a_series:.16g}")
    print(f"Z Sobol: {z_qmc:.16g} +/- batch-SE {z_qmc_batch_se:.3g}")
    print(f"normalization relative discrepancy: {abs(z_qmc - z_series) / z_series:.3g}")
    print(f"last series term: {abs(terms[-1]):.3g}")
    print(f"exact relative residual max: {np.max(np.abs(exact_relative_residual)):.3g}")
    print(
        "finite-difference RMSE: "
        + ", ".join(f"h={h:g}: {e:.3g}" for h, e in zip(fd_steps, fd_rmse, strict=True))
    )


if __name__ == "__main__":
    main()
