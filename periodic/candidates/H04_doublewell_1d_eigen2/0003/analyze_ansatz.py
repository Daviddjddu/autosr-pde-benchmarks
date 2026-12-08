"""Fit compact ansatzes for the second eigenpair of -psi''+5 cos(2x) psi.

All norms are RMS norms on [0, 2*pi], matching the requested normalization
integral psi**2 dx = 2*pi.  The reference solution is a converged
Rayleigh--Ritz calculation in the odd sine basis.
"""

from __future__ import annotations

import csv
from dataclasses import dataclass
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from numpy.typing import NDArray
from scipy.linalg import eigh_tridiagonal
from scipy.optimize import minimize
from scipy.special import mathieu_a, mathieu_b

A = 5.0
Q = A / 2.0
ROOT = Path(__file__).resolve().parent
N_GRID = 8192
X = 2.0 * np.pi * np.arange(N_GRID) / N_GRID


@dataclass(frozen=True)
class Metrics:
    wave_rms: float
    wave_max: float
    rayleigh: float
    lambda_error: float
    residual_rms: float
    residual_max: float


def sine_odd_reference(n_terms: int = 80) -> tuple[float, NDArray[np.float64]]:
    """Lowest state in span{sqrt(2) sin((2j+1)x)}, i.e. b_1(q)."""
    frequencies = 2 * np.arange(n_terms) + 1
    diagonal = frequencies.astype(float) ** 2
    # sin(x) cos(2x) = [sin(3x)-sin(x)]/2 gives the boundary correction.
    diagonal[0] -= A / 2.0
    off_diagonal = np.full(n_terms - 1, A / 2.0)
    values, vectors = eigh_tridiagonal(
        diagonal, off_diagonal, select="i", select_range=(0, 0)
    )
    coefficients = vectors[:, 0]
    if coefficients[0] < 0:
        coefficients *= -1
    return float(values[0]), coefficients


def evaluate_sine_series(coefficients: NDArray[np.float64]) -> NDArray[np.float64]:
    frequencies = 2 * np.arange(coefficients.size) + 1
    return np.sqrt(2.0) * np.sum(
        coefficients[:, None] * np.sin(frequencies[:, None] * X), axis=0
    )


def normalize(values: NDArray[np.float64]) -> NDArray[np.float64]:
    return values / np.sqrt(np.mean(values**2))


def align(
    values: NDArray[np.float64], target: NDArray[np.float64]
) -> NDArray[np.float64]:
    values = normalize(values)
    return values if np.mean(values * target) >= 0 else -values


def apply_operator(values: NDArray[np.float64]) -> NDArray[np.float64]:
    modes = np.fft.fftfreq(values.size, d=1.0 / values.size)
    minus_second_derivative = np.fft.ifft(modes**2 * np.fft.fft(values)).real
    return minus_second_derivative + A * np.cos(2.0 * X) * values


def model_exp(parameters: NDArray[np.float64], harmonics: int) -> NDArray[np.float64]:
    exponent = np.zeros_like(X)
    for j in range(harmonics):
        exponent += parameters[j] * np.cos(2.0 * (j + 1) * X)
    return normalize(np.sin(X) * np.exp(exponent))


def metrics(
    values: NDArray[np.float64], target: NDArray[np.float64], lam_ref: float
) -> Metrics:
    values = align(values, target)
    h_values = apply_operator(values)
    rayleigh = float(np.mean(values * h_values))
    residual = h_values - rayleigh * values
    difference = values - target
    return Metrics(
        wave_rms=float(np.sqrt(np.mean(difference**2))),
        wave_max=float(np.max(np.abs(difference))),
        rayleigh=rayleigh,
        lambda_error=abs(rayleigh - lam_ref),
        residual_rms=float(np.sqrt(np.mean(residual**2))),
        residual_max=float(np.max(np.abs(residual))),
    )


def objective(
    parameters: NDArray[np.float64],
    harmonics: int,
    kind: str,
    target: NDArray[np.float64],
) -> float:
    values = align(model_exp(parameters, harmonics), target)
    if kind == "waveform_L2":
        return float(np.mean((values - target) ** 2))
    h_values = apply_operator(values)
    rayleigh = float(np.mean(values * h_values))
    if kind == "Rayleigh":
        return rayleigh
    if kind == "PDE_residual":
        return float(np.mean((h_values - rayleigh * values) ** 2))
    raise ValueError(f"unknown objective: {kind}")


def fit_exponential(
    harmonics: int, kind: str, target: NDArray[np.float64]
) -> NDArray[np.float64]:
    start = np.array([-0.65, -0.03, -0.005][:harmonics])
    result = minimize(
        objective,
        start,
        args=(harmonics, kind, target),
        method="Nelder-Mead",
        options={"xatol": 1e-12, "fatol": 1e-14, "maxiter": 4000},
    )
    if not result.success:
        raise RuntimeError(f"{kind} fit failed: {result.message}")
    return np.asarray(result.x, dtype=float)


def rayleigh_ritz(n_terms: int) -> tuple[float, NDArray[np.float64]]:
    lam, coefficients = sine_odd_reference(n_terms)
    return lam, evaluate_sine_series(coefficients)


def write_csv(path: Path, rows: list[dict[str, object]]) -> None:
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def metric_row(
    name: str,
    count: int,
    values: NDArray[np.float64],
    target: NDArray[np.float64],
    lam_ref: float,
) -> dict[str, object]:
    item = metrics(values, target, lam_ref)
    return {
        "model": name,
        "shape_parameters": count,
        "wave_rms": f"{item.wave_rms:.12g}",
        "wave_max": f"{item.wave_max:.12g}",
        "rayleigh_lambda": f"{item.rayleigh:.12g}",
        "abs_lambda_error": f"{item.lambda_error:.12g}",
        "pde_residual_rms": f"{item.residual_rms:.12g}",
        "pde_residual_max": f"{item.residual_max:.12g}",
    }


def main() -> None:
    lam_ref, coefficients = sine_odd_reference()
    target = evaluate_sine_series(coefficients)

    ordering_rows = [
        {
            "rank": 1,
            "sector": "even, pi-periodic",
            "Mathieu": "a_0",
            "lambda": f"{mathieu_a(0, Q):.15g}",
        },
        {
            "rank": 2,
            "sector": "odd, anti-pi-periodic",
            "Mathieu": "b_1",
            "lambda": f"{mathieu_b(1, Q):.15g}",
        },
        {
            "rank": 3,
            "sector": "even, anti-pi-periodic",
            "Mathieu": "a_1",
            "lambda": f"{mathieu_a(1, Q):.15g}",
        },
        {
            "rank": 4,
            "sector": "odd, pi-periodic",
            "Mathieu": "b_2",
            "lambda": f"{mathieu_b(2, Q):.15g}",
        },
        {
            "rank": 5,
            "sector": "even, pi-periodic",
            "Mathieu": "a_2",
            "lambda": f"{mathieu_a(2, Q):.15g}",
        },
    ]
    write_csv(ROOT / "eigenvalue_ordering.csv", ordering_rows)

    convergence_rows: list[dict[str, object]] = []
    for size in [2, 3, 4, 5, 6, 8, 12, 20, 40, 80, 100]:
        lam, _ = sine_odd_reference(size)
        convergence_rows.append(
            {
                "sine_terms": size,
                "lambda": f"{lam:.16g}",
                "abs_error_vs_mathieu_b1": f"{abs(lam - mathieu_b(1, Q)):.6g}",
            }
        )
    write_csv(ROOT / "reference_convergence.csv", convergence_rows)

    coefficient_rows = [
        {"frequency": 2 * j + 1, "coefficient_in_sqrt2_sin_basis": f"{value:.16g}"}
        for j, value in enumerate(coefficients[:12])
    ]
    write_csv(ROOT / "reference_coefficients.csv", coefficient_rows)

    fit_rows: list[dict[str, object]] = []
    fitted: dict[tuple[int, str], NDArray[np.float64]] = {}
    for harmonics in [1, 2, 3]:
        for kind in ["waveform_L2", "Rayleigh", "PDE_residual"]:
            parameters = fit_exponential(harmonics, kind, target)
            fitted[(harmonics, kind)] = parameters
            values = model_exp(parameters, harmonics)
            item = metrics(values, target, lam_ref)
            fit_rows.append(
                {
                    "model": f"exp_{harmonics}_harmonic",
                    "objective": kind,
                    "parameters": " ".join(f"{p:.12g}" for p in parameters),
                    "wave_rms": f"{item.wave_rms:.12g}",
                    "rayleigh_lambda": f"{item.rayleigh:.12g}",
                    "abs_lambda_error": f"{item.lambda_error:.12g}",
                    "pde_residual_rms": f"{item.residual_rms:.12g}",
                }
            )
    write_csv(ROOT / "objective_comparison.csv", fit_rows)

    model_rows: list[dict[str, object]] = []
    model_rows.append(
        metric_row(
            "iteration_1_sqrt2_sin_x", 0, np.sqrt(2.0) * np.sin(X), target, lam_ref
        )
    )
    p1 = fitted[(1, "PDE_residual")]
    model_rows.append(
        metric_row("iteration_2_exp_cos2_PDE_fit", 1, model_exp(p1, 1), target, lam_ref)
    )
    p2 = fitted[(2, "PDE_residual")]
    model_rows.append(
        metric_row(
            "iteration_3_exp_cos2_cos4_PDE_fit", 2, model_exp(p2, 2), target, lam_ref
        )
    )
    for terms in [2, 3, 4, 5]:
        _, values = rayleigh_ritz(terms)
        model_rows.append(
            metric_row(
                f"Fourier_Ritz_{terms}_terms", terms - 1, values, target, lam_ref
            )
        )
    write_csv(ROOT / "model_comparison.csv", model_rows)

    # The five-term Ritz form is the selected elementary ansatz: it reaches
    # sub-micro-unit wave accuracy while remaining an explicit short sum.
    selected_terms = 5
    lam_selected, coeff_selected = sine_odd_reference(selected_terms)
    candidate = evaluate_sine_series(coeff_selected)
    candidate_metrics = metrics(candidate, target, lam_ref)
    ratios = coeff_selected[1:] / coeff_selected[0]
    scale = np.sqrt(2.0) * coeff_selected[0]
    write_csv(
        ROOT / "selected_coefficients.csv",
        [
            {
                "frequency": 2 * j + 1,
                "coefficient_in_explicit_sum": (
                    f"{scale * (1.0 if j == 0 else ratios[j - 1]):.16g}"
                ),
                "ratio_to_sin_x": f"{(1.0 if j == 0 else ratios[j - 1]):.16g}",
            }
            for j in range(selected_terms)
        ],
    )

    fig, ax = plt.subplots(figsize=(6.2, 5.4))
    ax.scatter(target[::16], candidate[::16], s=6, alpha=0.55)
    limits = [-1.05 * np.max(np.abs(target)), 1.05 * np.max(np.abs(target))]
    ax.plot(limits, limits, "k--", lw=1)
    ax.set(xlabel="reference psi", ylabel="ansatz psi", xlim=limits, ylim=limits)
    ax.set_title("Parity plot: selected five-harmonic Ritz ansatz")
    formula = (
        r"$\psi=C\sum_{j=0}^{4}r_{2j+1}\sin[(2j+1)x],\ r_1=1$"
        + "\n"
        + rf"$C={scale:.9f},\ (r_3,r_5)=({ratios[0]:.7f},{ratios[1]:.7f})$"
        + "\n"
        + rf"$(r_7,r_9)=({ratios[2]:.7f},{ratios[3]:.7f}),\ \lambda={lam_selected:.10f}$"
    )
    ax.text(
        0.03,
        0.97,
        formula,
        transform=ax.transAxes,
        va="top",
        fontsize=9,
        bbox={"facecolor": "white", "alpha": 0.9, "edgecolor": "0.7"},
    )
    fig.tight_layout()
    fig.savefig(ROOT / "parity_plot.png", dpi=180)
    plt.close(fig)

    residual = apply_operator(candidate) - lam_selected * candidate
    fig, axes = plt.subplots(2, 1, figsize=(8.0, 7.0), sharex=True)
    axes[0].plot(X, target, "k", lw=2, label="80-term reference")
    axes[0].plot(X, candidate, "--", lw=1.5, label="5-term ansatz")
    axes[0].set_ylabel(r"$\psi(x)$")
    axes[0].legend()
    axes[0].set_title("Selected ansatz and pointwise diagnostic")
    axes[1].plot(X, candidate - target, label="wavefunction error")
    axes[1].plot(X, residual, label="PDE residual", alpha=0.8)
    axes[1].set(xlabel=r"$x$", ylabel="error / residual")
    axes[1].legend()
    fig.tight_layout()
    fig.savefig(ROOT / "profiles_residuals.png", dpi=180)
    plt.close(fig)

    # Local sensitivity of the two largest coefficient ratios; smaller ratios fixed.
    perturbations = [-0.02, -0.01, 0.0, 0.01, 0.02]
    sensitivity_rows: list[dict[str, object]] = []
    for delta3 in perturbations:
        for delta5 in perturbations:
            trial = normalize(
                np.sin(X)
                + ratios[0] * (1.0 + delta3) * np.sin(3.0 * X)
                + ratios[1] * (1.0 + delta5) * np.sin(5.0 * X)
                + ratios[2] * np.sin(7.0 * X)
                + ratios[3] * np.sin(9.0 * X)
            )
            item = metrics(trial, target, lam_ref)
            sensitivity_rows.append(
                {
                    "relative_change_r3": delta3,
                    "relative_change_r5": delta5,
                    "wave_rms": f"{item.wave_rms:.9g}",
                    "lambda_error": f"{item.lambda_error:.9g}",
                    "pde_residual_rms": f"{item.residual_rms:.9g}",
                }
            )
    write_csv(ROOT / "coefficient_sensitivity.csv", sensitivity_rows)

    summary = f"""Reference lambda b1(2.5): {lam_ref:.15g}
SciPy Mathieu b1(2.5):       {mathieu_b(1, Q):.15g}
Selected 5-term lambda:      {lam_selected:.15g}
Selected coefficients in sqrt(2) sine basis: {coeff_selected!r}
Selected explicit scale C:   {scale:.15g}
Selected ratio r3:           {ratios[0]:.15g}
Selected ratio r5:           {ratios[1]:.15g}
Selected ratio r7:           {ratios[2]:.15g}
Selected ratio r9:           {ratios[3]:.15g}
Selected wave RMS error:     {candidate_metrics.wave_rms:.9g}
Selected wave max error:     {candidate_metrics.wave_max:.9g}
Selected lambda error:       {candidate_metrics.lambda_error:.9g}
Selected PDE residual RMS:   {candidate_metrics.residual_rms:.9g}
Selected PDE residual max:   {candidate_metrics.residual_max:.9g}
"""
    (ROOT / "analysis_summary.txt").write_text(summary, encoding="utf-8")
    print(summary)


if __name__ == "__main__":
    main()
