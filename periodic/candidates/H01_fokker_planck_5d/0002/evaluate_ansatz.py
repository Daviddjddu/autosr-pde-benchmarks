"""Evaluate three ansatz iterations for the periodic 5D FP problem.

The script is deterministic apart from explicitly seeded scrambled Sobol
cross-checks. It writes all tables and the diagnostic figure cited in
``ansatz.md``.
"""

from __future__ import annotations

import csv
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from scipy.optimize import least_squares
from scipy.special import iv, j0
from scipy.stats import qmc

OUT = Path(__file__).resolve().parent
COEFFICIENTS = np.array([1.0, 0.8, 0.6, 0.4, 0.2])
DIMENSION = len(COEFFICIENTS)


def fields(x: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Return V, |grad V|^2, and Delta V at row-wise points x."""
    s = np.cos(x) @ COEFFICIENTS
    sin_s = np.sin(s)
    cos_s = np.cos(s)
    v = sin_s
    s_i = -np.sin(x) * COEFFICIENTS
    grad_v = cos_s[:, None] * s_i
    grad_sq = np.sum(grad_v**2, axis=1)
    lap_v = -sin_s * np.sum(s_i**2, axis=1)
    lap_v -= cos_s * (np.cos(x) @ COEFFICIENTS)
    return v, grad_sq, lap_v


def sobol_points(power: int, seed: int) -> np.ndarray:
    sampler = qmc.Sobol(DIMENSION, scramble=True, seed=seed)
    return 2.0 * np.pi * sampler.random_base2(power)


def gibbs_normalization(
    beta: float = 1.0, max_harmonic: int = 80
) -> tuple[float, list[dict[str, float]]]:
    """Compute <exp(-2 beta V)> via its Fourier-Bessel series."""
    rows: list[dict[str, float]] = []
    total = float(iv(0, 2.0 * beta))
    rows.append({"harmonic_n": 0, "term": total, "partial_sum": total})
    for m in range(1, max_harmonic // 2 + 1):
        n = 2 * m
        term = 2.0 * float(iv(n, 2.0 * beta)) * (-1.0) ** m
        term *= float(np.prod(j0(n * COEFFICIENTS)))
        total += term
        rows.append({"harmonic_n": n, "term": term, "partial_sum": total})
        if m >= 5 and abs(term) < 1e-18:
            break
    return total, rows


def candidate_metrics(
    name: str,
    f: np.ndarray,
    fp: np.ndarray,
    fpp: np.ndarray,
    grad_sq: np.ndarray,
    lap_v: np.ndarray,
    amplitude_override: float | None = None,
) -> dict[str, float | str]:
    amplitude = (
        amplitude_override
        if amplitude_override is not None
        else 1.0 / np.sqrt(np.mean(f**2))
    )
    psi = amplitude * f
    operator_psi = -amplitude * ((fpp + fp) * grad_sq + (fp + f) * lap_v)
    eigenvalue = float(np.mean(operator_psi * psi) / np.mean(psi**2))
    residual = operator_psi - eigenvalue * psi
    return {
        "candidate": name,
        "normalization_A": amplitude,
        "lambda_L2_best": eigenvalue,
        "residual_rms": float(np.sqrt(np.mean(residual**2))),
        "residual_max_abs": float(np.max(np.abs(residual))),
        "psi_min": float(np.min(psi)),
        "psi_max": float(np.max(psi)),
    }


def exponential_ratio(
    beta: float, grad_sq: np.ndarray, lap_v: np.ndarray
) -> np.ndarray:
    """Return (L psi_beta)/psi_beta for psi_beta=exp(-beta V)."""
    return (beta - 1.0) * (lap_v - beta * grad_sq)


def fit_exponential(
    v: np.ndarray,
    grad_sq: np.ndarray,
    lap_v: np.ndarray,
) -> list[dict[str, float | str]]:
    rows: list[dict[str, float | str]] = []
    starts = (0.25, 0.70, 1.40, 2.00)
    formulations = ("direct_L2", "relative_L2", "direct_soft_l1")
    for formulation in formulations:
        current_formulation = formulation
        for start in starts:

            def residual(
                theta: np.ndarray, formulation_name: str = current_formulation
            ) -> np.ndarray:
                beta, eigenvalue = theta
                ratio = exponential_ratio(beta, grad_sq, lap_v) - eigenvalue
                if formulation_name == "relative_L2":
                    return ratio
                unnormalized = np.exp(-beta * v)
                amplitude = 1.0 / np.sqrt(np.mean(unnormalized**2))
                return amplitude * unnormalized * ratio

            loss = "soft_l1" if current_formulation == "direct_soft_l1" else "linear"
            result = least_squares(
                residual,
                x0=np.array([start, 0.0]),
                bounds=([-1.0, -5.0], [3.0, 5.0]),
                loss=loss,
                f_scale=0.05,
                xtol=1e-14,
                ftol=1e-14,
                gtol=1e-14,
                max_nfev=200,
            )
            final_residual = residual(result.x)
            singular_values = np.linalg.svd(result.jac, compute_uv=False)
            condition = float(singular_values[0] / singular_values[-1])
            rows.append(
                {
                    "formulation": formulation,
                    "start_beta": start,
                    "fit_beta": float(result.x[0]),
                    "fit_lambda": float(result.x[1]),
                    "residual_rms": float(np.sqrt(np.mean(final_residual**2))),
                    "jacobian_condition": condition,
                    "nfev": result.nfev,
                }
            )
    return rows


def finite_difference_residual(x: np.ndarray, h: float, amplitude: float) -> np.ndarray:
    """Independently difference -Delta psi-div(psi grad V) for Gibbs psi."""

    def psi(y: np.ndarray) -> np.ndarray:
        v, _, _ = fields(y)
        return amplitude * np.exp(-v)

    center = psi(x)
    lap_psi = np.zeros(len(x))
    div_flux = np.zeros(len(x))
    for axis in range(DIMENSION):
        x_plus = x.copy()
        x_minus = x.copy()
        x_plus[:, axis] += h
        x_minus[:, axis] -= h
        psi_plus = psi(x_plus)
        psi_minus = psi(x_minus)
        lap_psi += (psi_plus - 2.0 * center + psi_minus) / h**2

        v_plus, _, _ = fields(x_plus)
        v_minus, _, _ = fields(x_minus)
        s_plus = np.cos(x_plus) @ COEFFICIENTS
        s_minus = np.cos(x_minus) @ COEFFICIENTS
        grad_axis_plus = -np.cos(s_plus) * COEFFICIENTS[axis] * np.sin(x_plus[:, axis])
        grad_axis_minus = (
            -np.cos(s_minus) * COEFFICIENTS[axis] * np.sin(x_minus[:, axis])
        )
        flux_plus = amplitude * np.exp(-v_plus) * grad_axis_plus
        flux_minus = amplitude * np.exp(-v_minus) * grad_axis_minus
        div_flux += (flux_plus - flux_minus) / (2.0 * h)
    return -lap_psi - div_flux


def write_csv(name: str, rows: list[dict[str, object]]) -> None:
    with (OUT / name).open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def main() -> None:
    x = sobol_points(power=17, seed=20261026)
    v, grad_sq, lap_v = fields(x)

    z_bar, series_rows = gibbs_normalization()
    amplitude = 1.0 / np.sqrt(z_bar)
    write_csv("normalization_series.csv", series_rows)

    # The three documented iterations: constant, second-order Taylor, exact Gibbs.
    candidates: list[dict[str, float | str]] = []
    f0 = np.ones_like(v)
    candidates.append(
        candidate_metrics(
            "1_constant", f0, np.zeros_like(v), np.zeros_like(v), grad_sq, lap_v
        )
    )
    f2 = 1.0 - v + 0.5 * v**2
    candidates.append(
        candidate_metrics(
            "2_quadratic_Taylor", f2, -1.0 + v, np.ones_like(v), grad_sq, lap_v
        )
    )
    fg = np.exp(-v)
    candidates.append(
        candidate_metrics(
            "3_exact_Gibbs",
            fg,
            -fg,
            fg,
            grad_sq,
            lap_v,
            amplitude_override=amplitude,
        )
    )
    write_csv("candidate_metrics.csv", candidates)

    x_fit = sobol_points(power=14, seed=314159)
    v_fit, grad_sq_fit, lap_v_fit = fields(x_fit)
    fit_rows = fit_exponential(v_fit, grad_sq_fit, lap_v_fit)
    write_csv("fit_results.csv", fit_rows)

    fd_x = sobol_points(power=9, seed=271828)
    fd_rows: list[dict[str, float]] = []
    for h in (0.04, 0.02, 0.01, 0.005):
        residual = finite_difference_residual(fd_x, h, amplitude)
        fd_rows.append(
            {
                "h": h,
                "residual_rms": float(np.sqrt(np.mean(residual**2))),
                "residual_max_abs": float(np.max(np.abs(residual))),
            }
        )
    write_csv("finite_difference_check.csv", fd_rows)

    # Four independent scrambled Sobol estimates guard against a series mistake.
    qmc_rows: list[dict[str, float]] = []
    for seed in (11, 29, 47, 83):
        x_check = sobol_points(power=18, seed=seed)
        v_check, _, _ = fields(x_check)
        estimate = float(np.mean(np.exp(-2.0 * v_check)))
        qmc_rows.append(
            {
                "seed": seed,
                "mean_exp_minus_2V": estimate,
                "error_vs_series": estimate - z_bar,
            }
        )
    write_csv("normalization_qmc_check.csv", qmc_rows)

    beta_grid = np.linspace(0.0, 2.0, 301)
    direct_profile = []
    relative_profile = []
    for beta in beta_grid:
        ratio = exponential_ratio(beta, grad_sq_fit, lap_v_fit)
        relative_lambda = float(np.mean(ratio))
        relative_profile.append(float(np.sqrt(np.mean((ratio - relative_lambda) ** 2))))
        weight = np.exp(-2.0 * beta * v_fit)
        direct_lambda = float(np.sum(weight * ratio) / np.sum(weight))
        normalized_weight = weight / np.mean(weight)
        direct_profile.append(
            float(np.sqrt(np.mean(normalized_weight * (ratio - direct_lambda) ** 2)))
        )

    figure, axes = plt.subplots(2, 2, figsize=(11, 8.5))
    names = [str(row["candidate"]).split("_", 1)[1] for row in candidates]
    residuals = [max(float(row["residual_rms"]), 1e-18) for row in candidates]
    axes[0, 0].bar(names, residuals, color=["#8da0cb", "#fc8d62", "#66c2a5"])
    axes[0, 0].set_yscale("log")
    axes[0, 0].set_ylabel("strong residual RMS")
    axes[0, 0].set_title("Three ansatz iterations")

    axes[0, 1].semilogy(
        beta_grid, np.maximum(direct_profile, 1e-18), label="direct normalized L2"
    )
    axes[0, 1].semilogy(
        beta_grid, np.maximum(relative_profile, 1e-18), "--", label="relative L2"
    )
    axes[0, 1].axvline(1.0, color="black", linewidth=0.8)
    axes[0, 1].set_xlabel(r"exponent $\beta$")
    axes[0, 1].set_ylabel("profiled residual RMS")
    axes[0, 1].set_title(r"$\psi=A\exp(-\beta V)$, fitted $\lambda$")
    axes[0, 1].legend()

    axes[1, 0].loglog(
        [row["h"] for row in fd_rows],
        [row["residual_rms"] for row in fd_rows],
        "o-",
        label="finite-difference residual",
    )
    h_ref = np.array([0.005, 0.04])
    scale = float(fd_rows[-1]["residual_rms"]) / 0.005**2
    axes[1, 0].loglog(h_ref, scale * h_ref**2, ":", label=r"$O(h^2)$")
    axes[1, 0].set_xlabel("finite-difference step h")
    axes[1, 0].set_ylabel("residual RMS")
    axes[1, 0].set_title("Independent PDE check")
    axes[1, 0].legend()

    qmc_errors = np.array([float(row["error_vs_series"]) for row in qmc_rows])
    axes[1, 1].bar([str(int(row["seed"])) for row in qmc_rows], qmc_errors)
    axes[1, 1].axhline(0.0, color="black", linewidth=0.8)
    axes[1, 1].set_xlabel("scrambled Sobol seed")
    axes[1, 1].set_ylabel("QMC mean minus Bessel series")
    axes[1, 1].set_title(f"Normalization check; A={amplitude:.10f}")

    figure.suptitle(
        r"Final ansatz: $\lambda_1=0$, $\psi_1=A\exp[-\sin(\sum_i c_i\cos x_i)]$"
    )
    figure.tight_layout()
    figure.savefig(OUT / "ansatz_diagnostics.png", dpi=180)
    plt.close(figure)

    print(f"Z_bar={z_bar:.16g}")
    print(f"A={amplitude:.16g}")
    print("candidate metrics:")
    for row in candidates:
        print(row)
    print(
        "fit beta range:",
        min(float(row["fit_beta"]) for row in fit_rows),
        max(float(row["fit_beta"]) for row in fit_rows),
    )
    print("fit lambda max abs:", max(abs(float(row["fit_lambda"])) for row in fit_rows))
    print(
        "QMC max abs normalization error:",
        max(abs(float(row["error_vs_series"])) for row in qmc_rows),
    )


if __name__ == "__main__":
    main()
