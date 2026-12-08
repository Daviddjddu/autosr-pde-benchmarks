"""Fit compact positive ansatzes to the periodic Mathieu ground state.

All integrals use the periodic trapezoid rule on an endpoint-excluded uniform
grid.  The reference is an independently converged cosine-Galerkin solve.
"""

from __future__ import annotations

import csv
from dataclasses import dataclass
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from scipy.linalg import eigh
from scipy.optimize import least_squares, minimize
from scipy.special import mathieu_a

OUT = Path(__file__).resolve().parent
A = 5.0
NGRID = 16384
X = 2.0 * np.pi * np.arange(NGRID) / NGRID
V = A * np.cos(2.0 * X)


def reference_solution(n_modes: int = 120) -> tuple[float, np.ndarray, np.ndarray]:
    """Return eigenvalue, normalized grid values, and orthonormal coefficients."""
    n = np.arange(n_modes)
    hamiltonian = np.diag(4.0 * n**2)
    hamiltonian[0, 1] = hamiltonian[1, 0] = A / np.sqrt(2.0)
    for j in range(1, n_modes - 1):
        hamiltonian[j, j + 1] = hamiltonian[j + 1, j] = A / 2.0
    values, vectors = eigh(hamiltonian, subset_by_index=(0, 0))
    coeff = vectors[:, 0]
    if coeff[0] < 0.0:
        coeff *= -1.0
    psi = np.full_like(X, coeff[0])
    for j in range(1, n_modes):
        psi += np.sqrt(2.0) * coeff[j] * np.cos(2.0 * j * X)
    return float(values[0]), psi, coeff


def galerkin_solution(n_modes: int) -> tuple[float, np.ndarray, np.ndarray]:
    """Solve in span{1, sqrt(2)cos(2x), ..., sqrt(2)cos(2(n-1)x)}."""
    n = np.arange(n_modes)
    hamiltonian = np.diag(4.0 * n**2)
    hamiltonian[0, 1] = hamiltonian[1, 0] = A / np.sqrt(2.0)
    for j in range(1, n_modes - 1):
        hamiltonian[j, j + 1] = hamiltonian[j + 1, j] = A / 2.0
    values, vectors = eigh(hamiltonian, subset_by_index=(0, 0))
    coeff = vectors[:, 0]
    if coeff[0] < 0.0:
        coeff *= -1.0
    psi = np.full_like(X, coeff[0])
    for j in range(1, n_modes):
        psi += np.sqrt(2.0) * coeff[j] * np.cos(2.0 * j * X)
    return float(values[0]), psi, coeff


LAMBDA_REF, PSI_REF, COEFF_REF = reference_solution()


def normalized_exp(theta: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Return normalized exp(sum theta_k cos(2kx)) and first two derivatives."""
    harmonics = np.arange(1, theta.size + 1, dtype=float)
    angles = 2.0 * harmonics[:, None] * X[None, :]
    phase = theta @ np.cos(angles)
    phase_1 = (-2.0 * harmonics * theta) @ np.sin(angles)
    phase_2 = (-((2.0 * harmonics) ** 2) * theta) @ np.cos(angles)
    raw = np.exp(phase - np.max(phase))
    psi = raw / np.sqrt(np.mean(raw**2))
    psi_1 = psi * phase_1
    psi_2 = psi * (phase_2 + phase_1**2)
    return psi, psi_1, psi_2


def measures(theta: np.ndarray) -> dict[str, float]:
    psi, psi_1, psi_2 = normalized_exp(theta)
    rayleigh = float(np.mean(psi_1**2 + V * psi**2))
    residual = -psi_2 + V * psi - rayleigh * psi
    overlap = float(np.mean(psi * PSI_REF))
    return {
        "lambda": rayleigh,
        "lambda_error": abs(rayleigh - LAMBDA_REF),
        "psi_rel_l2": float(np.sqrt(np.mean((psi - PSI_REF) ** 2))),
        "psi_max_abs": float(np.max(np.abs(psi - PSI_REF))),
        "overlap_defect": 1.0 - overlap,
        "residual_rms": float(np.sqrt(np.mean(residual**2))),
        "residual_max": float(np.max(np.abs(residual))),
    }


def rayleigh(theta: np.ndarray) -> float:
    return measures(theta)["lambda"]


def waveform_residual(theta: np.ndarray) -> np.ndarray:
    return normalized_exp(theta)[0] - PSI_REF


def pde_residual(theta: np.ndarray) -> np.ndarray:
    psi, _, psi_2 = normalized_exp(theta)
    lam = measures(theta)["lambda"]
    return -psi_2 + V * psi - lam * psi


def log_fit(k: int) -> np.ndarray:
    design = np.column_stack(
        [np.ones(NGRID)] + [np.cos(2.0 * j * X) for j in range(1, k + 1)]
    )
    beta, *_ = np.linalg.lstsq(design, np.log(PSI_REF), rcond=None)
    return beta[1:]


@dataclass
class Fit:
    iteration: int
    objective: str
    theta: np.ndarray
    metrics: dict[str, float]
    success: bool


def fit_all() -> list[Fit]:
    fits: list[Fit] = []
    for k in (1, 2, 3):
        seed = log_fit(k)
        methods: list[tuple[str, np.ndarray, bool]] = [("log-waveform LS", seed, True)]

        direct = least_squares(
            waveform_residual,
            seed,
            method="trf",
            xtol=1e-13,
            ftol=1e-13,
            gtol=1e-13,
            max_nfev=1000,
        )
        methods.append(("waveform LS", direct.x, direct.success))

        energy = minimize(
            rayleigh,
            seed,
            method="BFGS",
            options={"gtol": 1e-11, "maxiter": 1000},
        )
        # BFGS can report precision loss after reaching a stationary point.
        methods.append(("Rayleigh energy", energy.x, np.isfinite(energy.fun)))

        pde = least_squares(
            pde_residual,
            seed,
            method="trf",
            xtol=1e-13,
            ftol=1e-13,
            gtol=1e-13,
            max_nfev=1000,
        )
        methods.append(("PDE residual LS", pde.x, pde.success))

        for objective, theta, success in methods:
            fits.append(Fit(k, objective, theta, measures(theta), success))
    return fits


def write_tables(fits: list[Fit]) -> None:
    fieldnames = [
        "iteration",
        "objective",
        "theta_1",
        "theta_2",
        "theta_3",
        "lambda",
        "lambda_error",
        "psi_rel_l2",
        "psi_max_abs",
        "overlap_defect",
        "residual_rms",
        "residual_max",
        "success",
    ]
    with (OUT / "fit_comparison.csv").open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames)
        writer.writeheader()
        for fit in fits:
            row: dict[str, object] = {
                "iteration": fit.iteration,
                "objective": fit.objective,
                "success": fit.success,
            }
            row.update({f"theta_{j + 1}": value for j, value in enumerate(fit.theta)})
            for j in range(fit.theta.size, 3):
                row[f"theta_{j + 1}"] = ""
            row.update(fit.metrics)
            writer.writerow(row)

    convergence_rows = []
    for modes in (20, 40, 80, 120, 180):
        lam, psi, _ = reference_solution(modes)
        convergence_rows.append(
            (modes, lam, abs(lam - LAMBDA_REF), np.sqrt(np.mean((psi - PSI_REF) ** 2)))
        )
    np.savetxt(
        OUT / "reference_convergence.csv",
        np.asarray(convergence_rows),
        delimiter=",",
        header="cosine_modes,lambda,lambda_error_vs_120,psi_l2_vs_120",
        comments="",
    )


def fourier_metrics(n_modes: int) -> tuple[dict[str, float], np.ndarray, np.ndarray]:
    lam, psi, orthonormal_coeff = galerkin_solution(n_modes)
    # For a Galerkin eigenvector, all represented residual modes vanish.  The
    # sole residual is the next cosine mode created by V times the last mode.
    residual_rms = abs(A * orthonormal_coeff[-1] / 2.0)
    residual_max = np.sqrt(2.0) * residual_rms
    metric = {
        "lambda": lam,
        "lambda_error": abs(lam - LAMBDA_REF),
        "psi_rel_l2": float(np.sqrt(np.mean((psi - PSI_REF) ** 2))),
        "psi_max_abs": float(np.max(np.abs(psi - PSI_REF))),
        "overlap_defect": float(1.0 - np.mean(psi * PSI_REF)),
        "residual_rms": residual_rms,
        "residual_max": residual_max,
        "minimum_psi": float(psi.min()),
    }
    # Convert orthonormal-basis coefficients to literal cosine coefficients.
    literal_coeff = orthonormal_coeff.copy()
    literal_coeff[1:] *= np.sqrt(2.0)
    return metric, psi, literal_coeff


def write_fourier_table() -> None:
    columns = [
        "modes",
        "lambda",
        "lambda_error",
        "psi_rel_l2",
        "psi_max_abs",
        "overlap_defect",
        "residual_rms",
        "residual_max",
        "minimum_psi",
        "c0",
        "c1",
        "c2",
        "c3",
        "c4",
        "c5",
    ]
    with (OUT / "fourier_galerkin.csv").open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=columns)
        writer.writeheader()
        for modes in range(2, 7):
            metric, _, coeff = fourier_metrics(modes)
            row: dict[str, object] = {"modes": modes, **metric}
            for j in range(6):
                row[f"c{j}"] = coeff[j] if j < modes else ""
            writer.writerow(row)


def make_plot(n_modes: int) -> None:
    metric, psi, coeff = fourier_metrics(n_modes)
    lam = metric["lambda"]
    # Evaluate the differential residual independently on the grid.
    psi_2 = np.zeros_like(X)
    for j in range(1, n_modes):
        psi_2 -= (2.0 * j) ** 2 * coeff[j] * np.cos(2.0 * j * X)
    residual = -psi_2 + V * psi - lam * psi
    fig, axes = plt.subplots(1, 3, figsize=(15, 4.3))

    axes[0].plot(X, PSI_REF, color="black", lw=2, label="spectral reference")
    axes[0].plot(X, psi, "--", color="tab:blue", lw=1.6, label="ansatz")
    axes[0].set(xlabel="$x$", ylabel="$\\psi(x)$", xlim=(0, 2 * np.pi))
    axes[0].legend(frameon=False)

    axes[1].plot(PSI_REF, psi, ".", ms=1.2, alpha=0.5)
    bounds = [
        float(min(PSI_REF.min(), psi.min())),
        float(max(PSI_REF.max(), psi.max())),
    ]
    axes[1].plot(bounds, bounds, color="black", lw=1)
    axes[1].set(xlabel="reference $\\psi$", ylabel="ansatz $\\psi$", title="Parity")

    axes[2].plot(X, residual, color="tab:red", lw=1)
    axes[2].axhline(0.0, color="black", lw=0.7)
    axes[2].set(
        xlabel="$x$", ylabel="$-\\psi''+V\\psi-\\lambda\\psi$", xlim=(0, 2 * np.pi)
    )

    coeff_text = ", ".join(f"{value:.9g}" for value in coeff)
    fig.suptitle(
        f"$\\psi=\\sum_{{k=0}}^4 c_k\\cos(2kx)$, "
        f"$c=({coeff_text})$, $\\lambda={lam:.10f}$"
    )
    fig.tight_layout()
    fig.savefig(OUT / "ansatz_diagnostics.png", dpi=180)
    plt.close(fig)


def rounded_sensitivity(best: Fit) -> None:
    rows = []
    for digits in (3, 4, 5, 6, 8, 10):
        theta = np.round(best.theta, digits)
        metric = measures(theta)
        rows.append(
            [
                digits,
                *theta,
                metric["lambda"],
                metric["lambda_error"],
                metric["psi_rel_l2"],
                metric["residual_rms"],
            ]
        )
    np.savetxt(
        OUT / "rounding_sensitivity.csv",
        np.asarray(rows),
        delimiter=",",
        header=(
            "decimal_places,theta_1,theta_2,theta_3,lambda,lambda_error,"
            "psi_rel_l2,residual_rms"
        ),
        comments="",
    )


def fourier_rounding_sensitivity(n_modes: int = 5) -> None:
    """Quantify the effect of publishing a finite number of coefficient digits."""
    _, _, full_coeff = fourier_metrics(n_modes)
    rows = []
    for digits in (4, 5, 6, 8, 10, 12):
        coeff = np.round(full_coeff, digits)
        norm = np.sqrt(coeff[0] ** 2 + 0.5 * np.sum(coeff[1:] ** 2))
        coeff /= norm
        psi = np.full_like(X, coeff[0])
        psi_1 = np.zeros_like(X)
        psi_2 = np.zeros_like(X)
        for j in range(1, n_modes):
            angle = 2.0 * j * X
            psi += coeff[j] * np.cos(angle)
            psi_1 -= 2.0 * j * coeff[j] * np.sin(angle)
            psi_2 -= (2.0 * j) ** 2 * coeff[j] * np.cos(angle)
        lam = float(np.mean(psi_1**2 + V * psi**2))
        residual = -psi_2 + V * psi - lam * psi
        rows.append(
            [
                digits,
                lam,
                abs(lam - LAMBDA_REF),
                np.sqrt(np.mean((psi - PSI_REF) ** 2)),
                np.sqrt(np.mean(residual**2)),
                np.max(np.abs(residual)),
            ]
        )
    np.savetxt(
        OUT / "fourier_rounding_sensitivity.csv",
        np.asarray(rows),
        delimiter=",",
        header=(
            "decimal_places,lambda,lambda_error,psi_rel_l2,residual_rms,residual_max"
        ),
        comments="",
    )


def main() -> None:
    assert abs(np.mean(PSI_REF**2) - 1.0) < 1e-12
    assert PSI_REF.min() > 0.0
    fits = fit_all()
    write_tables(fits)
    write_fourier_table()
    best = next(
        fit for fit in fits if fit.iteration == 3 and fit.objective == "Rayleigh energy"
    )
    make_plot(5)
    rounded_sensitivity(best)
    fourier_rounding_sensitivity(5)
    print(f"reference lambda = {LAMBDA_REF:.15g}")
    print(f"scipy mathieu_a(0, 2.5) = {mathieu_a(0, 2.5):.15g}")
    for fit in fits:
        theta = " ".join(f"{value:+.10g}" for value in fit.theta)
        print(
            f"K={fit.iteration} {fit.objective:17s} theta=[{theta}] "
            f"lambda={fit.metrics['lambda']:.12g} "
            f"L2={fit.metrics['psi_rel_l2']:.3e} "
            f"PDE={fit.metrics['residual_rms']:.3e}"
        )
    for modes in range(2, 7):
        metric, _, coeff = fourier_metrics(modes)
        coeff_text = " ".join(f"{value:+.12g}" for value in coeff)
        print(
            f"Fourier M={modes} c=[{coeff_text}] lambda={metric['lambda']:.12g} "
            f"L2={metric['psi_rel_l2']:.3e} PDE={metric['residual_rms']:.3e}"
        )


if __name__ == "__main__":
    main()
