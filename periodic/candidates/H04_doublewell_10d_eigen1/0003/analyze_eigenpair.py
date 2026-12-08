"""Reproducible analysis for the periodic separable double-well eigenpair.

All quantities are nondimensional.  The one-dimensional operator is
H_a = -d^2/dx^2 + a cos(2x) on [0, 2 pi] with periodic boundary conditions.
"""

from __future__ import annotations

from pathlib import Path

import matplotlib.pyplot as plt
import mpmath as mp
import numpy as np
import pandas as pd
from scipy.linalg import eigh_tridiagonal
from scipy.optimize import minimize_scalar
from scipy.special import mathieu_a

OUT = Path(__file__).parent
GRID_SIZE = 8192


def cosine_hamiltonian(a: float, n_modes: int) -> tuple[np.ndarray, np.ndarray]:
    """Return the normalized cosine-basis Ritz matrix for the even ground state."""
    diagonal = (2.0 * np.arange(n_modes)) ** 2
    off_diagonal = np.full(n_modes - 1, a / 2.0)
    if n_modes > 1:
        off_diagonal[0] = a / np.sqrt(2.0)
    return diagonal, off_diagonal


def fourier_ground_state(a: float, n_modes: int) -> tuple[float, np.ndarray]:
    """Smallest Ritz eigenvalue and normalized basis coefficients."""
    diagonal, off_diagonal = cosine_hamiltonian(a, n_modes)
    values, vectors = eigh_tridiagonal(
        diagonal, off_diagonal, select="i", select_range=(0, 0)
    )
    return float(values[0]), vectors[:, 0]


def evaluate_cosine_series(coefficients: np.ndarray, x: np.ndarray) -> np.ndarray:
    """Evaluate c_0 + sqrt(2) sum_{n>=1} c_n cos(2 n x)."""
    modes = np.arange(len(coefficients))[:, None]
    basis = np.cos(2.0 * modes * x[None, :])
    basis[1:] *= np.sqrt(2.0)
    return coefficients @ basis


def evaluate_second_derivative(coefficients: np.ndarray, x: np.ndarray) -> np.ndarray:
    """Evaluate the second derivative of ``evaluate_cosine_series``."""
    modes = np.arange(len(coefficients))[:, None]
    basis = -(2.0 * modes) ** 2 * np.cos(2.0 * modes * x[None, :])
    basis[1:] *= np.sqrt(2.0)
    return coefficients @ basis


def periodic_average(values: np.ndarray) -> float:
    """Uniform-grid periodic average (endpoint excluded)."""
    return float(np.mean(values))


def exponential_trial_energy(a: float) -> tuple[float, float]:
    """Optimize normalized exp(b cos(2x)) in the Rayleigh quotient."""
    x = 2.0 * np.pi * np.arange(GRID_SIZE) / GRID_SIZE

    def quotient(b: float) -> float:
        raw = np.exp(b * np.cos(2.0 * x))
        norm = np.sqrt(periodic_average(raw**2))
        f = raw / norm
        derivative = -2.0 * b * np.sin(2.0 * x) * f
        return periodic_average(derivative**2 + a * np.cos(2.0 * x) * f**2)

    result = minimize_scalar(quotient, bracket=(-1.0, 0.0))
    if not result.success:
        raise RuntimeError(result.message)
    return float(result.fun), float(result.x)


def collocation_residual(a: float, energy: float, coefficients: np.ndarray) -> float:
    """Return max pointwise residual of the spectral state on a dense grid."""
    x = 2.0 * np.pi * np.arange(GRID_SIZE) / GRID_SIZE
    f = evaluate_cosine_series(coefficients, x)
    f_second = evaluate_second_derivative(coefficients, x)
    residual = -f_second + a * np.cos(2.0 * x) * f - energy * f
    return float(np.max(np.abs(residual)))


def high_precision_ground_energy(a: str, n_modes: int = 20) -> mp.mpf:
    """Independent high-precision symmetric-eigensystem reference calculation."""
    old_dps = mp.mp.dps
    mp.mp.dps = 60
    try:
        amplitude = mp.mpf(a)
        matrix = mp.matrix(n_modes)
        for mode in range(n_modes):
            matrix[mode, mode] = (2 * mode) ** 2
            if mode + 1 < n_modes:
                coupling = amplitude / (mp.sqrt(2) if mode == 0 else 2)
                matrix[mode, mode + 1] = coupling
                matrix[mode + 1, mode] = coupling
        values, _ = mp.eigsy(matrix)
        return values[0]
    finally:
        mp.mp.dps = old_dps


def main() -> None:
    amplitudes = [1.5, 0.2]
    rows: list[dict[str, float | int | str]] = []
    final_states: dict[float, tuple[float, np.ndarray]] = {}
    for a in amplitudes:
        exp_energy, exponent = exponential_trial_energy(a)
        rows.append(
            {
                "amplitude": a,
                "method": "optimized_exp_cosine_Ritz",
                "n_modes": 0,
                "energy": exp_energy,
                "parameter": exponent,
                "max_collocation_residual": np.nan,
            }
        )
        for n_modes in [1, 2, 3, 4, 6, 8, 12, 20, 32, 48]:
            energy, coefficients = fourier_ground_state(a, n_modes)
            rows.append(
                {
                    "amplitude": a,
                    "method": "Fourier_Galerkin",
                    "n_modes": n_modes,
                    "energy": energy,
                    "parameter": np.nan,
                    "max_collocation_residual": collocation_residual(
                        a, energy, coefficients
                    ),
                }
            )
        final_states[a] = fourier_ground_state(a, 48)

    results = pd.DataFrame(rows)
    results.to_csv(OUT / "fit_results.csv", index=False)
    energy_15, coeff_15 = final_states[1.5]
    energy_02, coeff_02 = final_states[0.2]
    total_energy = energy_15 + 9.0 * energy_02
    characteristic_15 = float(mathieu_a(0, 1.5 / 2.0))
    characteristic_02 = float(mathieu_a(0, 0.2 / 2.0))
    old_dps = mp.mp.dps
    mp.mp.dps = 60
    try:
        high_precision_15 = high_precision_ground_energy("1.5")
        high_precision_02 = high_precision_ground_energy("0.2")
        high_precision_total = high_precision_15 + 9 * high_precision_02
    finally:
        mp.mp.dps = old_dps
    summary = pd.DataFrame(
        [
            {
                "lambda_1_a_1.5": energy_15,
                "lambda_1_a_0.2": energy_02,
                "lambda_total": total_energy,
                "lambda_total_mathieu": characteristic_15 + 9.0 * characteristic_02,
                "max_mathieu_discrepancy": max(
                    abs(energy_15 - characteristic_15),
                    abs(energy_02 - characteristic_02),
                ),
                "residual_a_1.5": collocation_residual(1.5, energy_15, coeff_15),
                "residual_a_0.2": collocation_residual(0.2, energy_02, coeff_02),
            }
        ]
    )
    summary.to_csv(OUT / "summary.csv", index=False)
    (OUT / "high_precision_reference.txt").write_text(
        "N=20 cosine Galerkin calculation, mpmath eigsy at 60 decimal digits\n"
        f"lambda_1(a=1.5) = {mp.nstr(high_precision_15, 60)}\n"
        f"lambda_1(a=0.2) = {mp.nstr(high_precision_02, 60)}\n"
        f"lambda_total = {mp.nstr(high_precision_total, 60)}\n"
    )
    coefficient_rows: list[dict[str, float | int]] = []
    for a, (energy, coefficients) in final_states.items():
        if coefficients[0] < 0:
            coefficients = -coefficients
        for mode, coefficient in enumerate(coefficients[:8]):
            coefficient_rows.append(
                {
                    "amplitude": a,
                    "energy": energy,
                    "mode": mode,
                    "basis_coefficient": coefficient,
                }
            )
    pd.DataFrame(coefficient_rows).to_csv(OUT / "factor_coefficients.csv", index=False)

    fig, axes = plt.subplots(1, 2, figsize=(11, 4.2))
    for a, color in [(1.5, "#377eb8"), (0.2, "#e41a1c")]:
        sub = results[(results.amplitude == a) & (results.method == "Fourier_Galerkin")]
        reference = float(sub.iloc[-1].energy)
        axes[0].semilogy(
            sub.n_modes, np.maximum(sub.energy - reference, 1e-18), "o-", color=color,
            label=fr"$a={a}$",
        )
    axes[0].set(xlabel="number of cosine modes", ylabel="Ritz energy error", title="Spectral convergence")
    axes[0].legend()

    x = np.linspace(0.0, 2.0 * np.pi, 1000, endpoint=False)
    for a, color in [(1.5, "#377eb8"), (0.2, "#e41a1c")]:
        energy, coefficients = final_states[a]
        f = evaluate_cosine_series(coefficients, x)
        if f[0] < 0:
            f = -f
        axes[1].plot(x, f, color=color, label=fr"$a={a}$, $E={energy:.9f}$")
    axes[1].set(xlabel="$x$", ylabel="normalized 1D factor", title="Ground-state factors")
    axes[1].legend()
    fig.tight_layout()
    fig.savefig(OUT / "diagnostics.png", dpi=180)


if __name__ == "__main__":
    main()
