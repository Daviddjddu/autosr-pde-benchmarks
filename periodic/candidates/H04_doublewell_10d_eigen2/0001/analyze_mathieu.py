"""Reproducible analysis for the 10D separable periodic double-well problem.

The three numbered sections are successive ansatz checks: tensor-product
ordering, Fourier spectral convergence, and normalization/residual validation.
"""

from __future__ import annotations

import csv
import json
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from scipy.linalg import eigh
from scipy.special import mathieu_a, mathieu_b

OUT = Path(__file__).resolve().parent
PI2 = 2.0 * np.pi
HIGH_A = 1.5
LOW_A = 0.2
HIGH_Q = HIGH_A / 2.0
LOW_Q = LOW_A / 2.0


def fourier_hamiltonian(amplitude: float, cutoff: int) -> tuple[np.ndarray, np.ndarray]:
    """Return the Fourier matrix of -d^2/dx^2 + amplitude*cos(2x)."""
    modes = np.arange(-cutoff, cutoff + 1)
    hamiltonian = np.diag(modes.astype(float) ** 2)
    for j, mode in enumerate(modes):
        for neighbor in (mode - 2, mode + 2):
            if -cutoff <= neighbor <= cutoff:
                hamiltonian[j, neighbor + cutoff] += amplitude / 2.0
    return modes, hamiltonian


def spectral_pair(amplitude: float, cutoff: int, index: int) -> tuple[float, np.ndarray, np.ndarray]:
    """Obtain one normalized Fourier eigenpair (mean-square norm one)."""
    modes, hamiltonian = fourier_hamiltonian(amplitude, cutoff)
    eigenvalues, vectors = eigh(hamiltonian)
    coeffs = vectors[:, index].astype(complex)
    # The b_1 vector is antisymmetric and therefore represents an imaginary sine
    # series in the complex basis. A phase makes its physical profile real.
    if np.max(np.abs(coeffs[::-1] + coeffs)) < 1e-8:
        coeffs *= -1j
    values_at_zero = np.sum(coeffs)
    if abs(values_at_zero) > 1e-10 and values_at_zero.real < 0:
        coeffs *= -1.0
    return float(eigenvalues[index]), modes, coeffs


def evaluate_fourier(modes: np.ndarray, coeffs: np.ndarray, x: np.ndarray) -> np.ndarray:
    return np.real(np.exp(1j * np.outer(x, modes)) @ coeffs)


def h_apply_fourier(
    amplitude: float, modes: np.ndarray, coeffs: np.ndarray, x: np.ndarray
) -> np.ndarray:
    h_coeffs = modes**2 * coeffs
    for j, mode in enumerate(modes):
        for neighbor in (mode - 2, mode + 2):
            matching = np.where(modes == neighbor)[0]
            if matching.size:
                h_coeffs[j] += amplitude * coeffs[matching[0]] / 2.0
    return np.real(np.exp(1j * np.outer(x, modes)) @ h_coeffs)


def main() -> None:
    # Loop 1: exact separation and ordering of the low tensor-product branches.
    high_levels = [float(mathieu_a(0, HIGH_Q)), float(mathieu_b(1, HIGH_Q)), float(mathieu_a(1, HIGH_Q))]
    low_levels = [float(mathieu_a(0, LOW_Q)), float(mathieu_b(1, LOW_Q)), float(mathieu_a(1, LOW_Q))]
    branches = [
        ("ground: c0(high) c0(low)^9", high_levels[0] + 9 * low_levels[0], 1),
        ("candidate: s1(high) c0(low)^9", high_levels[1] + 9 * low_levels[0], 1),
        ("weak excitation: c0(high) s1(low) c0(low)^8", high_levels[0] + low_levels[1] + 8 * low_levels[0], 9),
        ("high cosine: c1(high) c0(low)^9", high_levels[2] + 9 * low_levels[0], 1),
        ("weak cosine: c0(high) c1(low) c0(low)^8", high_levels[0] + low_levels[2] + 8 * low_levels[0], 9),
    ]
    branches.sort(key=lambda item: item[1])
    with (OUT / "low_branches.csv").open("w", newline="") as handle:
        writer = csv.writer(handle)
        writer.writerow(["branch", "eigenvalue", "multiplicity"])
        writer.writerows(branches)

    # Loop 2: independently reproduce a0 and b1 with increasing Fourier cutoff.
    cutoffs = np.array([3, 5, 7, 10, 15, 20, 30, 40])
    convergence: dict[str, list[float]] = {"cutoff": cutoffs.tolist()}
    references = {
        "high_a0": high_levels[0],
        "high_b1": high_levels[1],
        "low_a0": low_levels[0],
    }
    settings = {"high_a0": (HIGH_A, 0), "high_b1": (HIGH_A, 1), "low_a0": (LOW_A, 0)}
    for name, (amplitude, index) in settings.items():
        errors = []
        for cutoff in cutoffs:
            value, _, _ = spectral_pair(amplitude, int(cutoff), index)
            errors.append(abs(value - references[name]))
        convergence[name] = errors
    with (OUT / "spectral_convergence.csv").open("w", newline="") as handle:
        writer = csv.writer(handle)
        writer.writerow(["cutoff", "high_a0_abs_error", "high_b1_abs_error", "low_a0_abs_error"])
        writer.writerows(
            zip(
                convergence["cutoff"],
                convergence["high_a0"],
                convergence["high_b1"],
                convergence["low_a0"],
                strict=True,
            )
        )

    # Loop 3: residual and quadrature checks for the chosen 10D product ansatz.
    selected_high, high_modes, high_coeffs = spectral_pair(HIGH_A, 40, 1)
    selected_low, low_modes, low_coeffs = spectral_pair(LOW_A, 40, 0)
    selected_value = selected_high + 9.0 * selected_low
    grid = np.linspace(0.0, PI2, 8192, endpoint=False)
    high_profile = evaluate_fourier(high_modes, high_coeffs, grid)
    low_profile = evaluate_fourier(low_modes, low_coeffs, grid)
    high_residual = h_apply_fourier(HIGH_A, high_modes, high_coeffs, grid) - selected_high * high_profile
    low_residual = h_apply_fourier(LOW_A, low_modes, low_coeffs, grid) - selected_low * low_profile
    diagnostics = {
        "q_high": HIGH_Q,
        "q_low": LOW_Q,
        "lambda_high_b1": selected_high,
        "lambda_low_a0": selected_low,
        "lambda_second_10d": selected_value,
        "lambda_ground_10d": high_levels[0] + 9.0 * low_levels[0],
        "spectral_gap": selected_value - (high_levels[0] + 9.0 * low_levels[0]),
        "next_branch_value": branches[2][1],
        "next_branch_gap": branches[2][1] - selected_value,
        "mean_square_high_factor": float(np.mean(high_profile**2)),
        "mean_square_low_factor": float(np.mean(low_profile**2)),
        "max_abs_high_1d_residual": float(np.max(np.abs(high_residual))),
        "max_abs_low_1d_residual": float(np.max(np.abs(low_residual))),
        "max_abs_10d_residual_bound": float(
            np.max(np.abs(high_residual)) * np.max(np.abs(low_profile)) ** 9
            + 9.0 * np.max(np.abs(low_residual)) * np.max(np.abs(high_profile)) * np.max(np.abs(low_profile)) ** 8
        ),
    }
    with (OUT / "analysis_results.json").open("w") as handle:
        json.dump(diagnostics, handle, indent=2)

    coefficients = np.column_stack((high_modes, high_coeffs.real, low_modes, low_coeffs.real))
    np.savetxt(
        OUT / "fourier_coefficients.csv",
        coefficients,
        delimiter=",",
        header="mode_high,b1_high_coefficient,mode_low,a0_low_coefficient",
        comments="",
    )

    plt.rcParams.update({"figure.dpi": 150, "axes.grid": True, "grid.alpha": 0.25})
    figure, axis = plt.subplots(figsize=(9, 4.6))
    labels = [item[0].replace(" c0", "\nc0") for item in branches]
    axis.scatter(range(len(branches)), [item[1] for item in branches], s=65, color="#1769aa")
    for number, (_, value, multiplicity) in enumerate(branches):
        axis.annotate(f"{value:.9f}\nmult. {multiplicity}", (number, value), xytext=(0, 8), textcoords="offset points", ha="center", fontsize=8)
    axis.set_xticks(range(len(branches)), labels, rotation=12, ha="right")
    axis.set_ylabel("10D eigenvalue")
    axis.set_title("Loop 1: separated low-energy branches")
    figure.tight_layout()
    figure.savefig(OUT / "branch_comparison.png")
    plt.close(figure)

    figure, axes = plt.subplots(1, 2, figsize=(9, 3.7), sharex=True)
    view = np.linspace(0.0, PI2, 1000)
    axes[0].plot(view, evaluate_fourier(high_modes, high_coeffs, view), color="#a21a1a")
    axes[0].set_title(f"s1(x; q=0.75), b1={selected_high:.9f}")
    axes[0].set_ylabel("normalized factor")
    axes[1].plot(view, evaluate_fourier(low_modes, low_coeffs, view), color="#1769aa")
    axes[1].set_title(f"c0(x; q=0.10), a0={selected_low:.9f}")
    for axis in axes:
        axis.set_xlabel("x")
        axis.set_xlim(0, PI2)
    figure.suptitle(r"Current ansatz: $\psi=s_1(x_1;0.75)\prod_{i=2}^{10}c_0(x_i;0.10)$")
    figure.tight_layout()
    figure.savefig(OUT / "mathieu_factors.png")
    plt.close(figure)

    figure, axis = plt.subplots(figsize=(7, 4))
    for name, errors in convergence.items():
        if name == "cutoff":
            continue
        axis.semilogy(cutoffs, np.maximum(errors, 1e-16), marker="o", label=name)
    axis.set_xlabel("Fourier cutoff N")
    axis.set_ylabel("absolute error vs. Mathieu characteristic value")
    axis.set_title("Loop 2: Fourier spectral convergence")
    axis.legend()
    figure.tight_layout()
    figure.savefig(OUT / "spectral_convergence.png")
    plt.close(figure)

    print(json.dumps(diagnostics, indent=2))


if __name__ == "__main__":
    main()
