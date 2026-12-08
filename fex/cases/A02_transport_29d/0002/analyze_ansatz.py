"""Reproducible checks for a transport-equation ansatz.

The problem has no observational data, so the diagnostics evaluate the stated
initial condition and PDE residual on a deterministic interior grid.  Three
successive candidate families are compared:
  A: static initial trace;
  B: phase-shifted traveling wave with an intentionally incorrect speed;
  C: speed constrained by the conservation law.
"""

from __future__ import annotations

from pathlib import Path

import matplotlib
import numpy as np
import pandas as pd

matplotlib.use("Agg")

from matplotlib import pyplot as plt
from scipy.optimize import minimize_scalar

D = 29
K = np.pi / 4.0
TRANSPORT_SPEED = 4.0 / (np.pi * D)
SEED = 20261018
OUT = Path(__file__).resolve().parent


def phase(t: np.ndarray, x: np.ndarray, omega: float) -> np.ndarray:
    """Return k sum_i x_i + omega t for a batch of d-dimensional points."""
    return K * x.sum(axis=1) + omega * t


def solution(t: np.ndarray, x: np.ndarray, omega: float) -> np.ndarray:
    """Evaluate sin(k sum_i x_i + omega t)."""
    return np.sin(phase(t, x, omega))


def analytic_residual(t: np.ndarray, x: np.ndarray, omega: float) -> np.ndarray:
    """Evaluate (pi*d/4) u_t - sum_i u_xi analytically."""
    return (np.pi * D / 4.0 * omega - D * K) * np.cos(phase(t, x, omega))


def central_difference_residual(
    t: np.ndarray, x: np.ndarray, omega: float, h: float = 1.0e-5
) -> np.ndarray:
    """Independently approximate the PDE residual with centered differences."""
    ut = (solution(t + h, x, omega) - solution(t - h, x, omega)) / (2.0 * h)
    ux_sum = np.zeros_like(t)
    for coordinate in range(D):
        perturbation = np.zeros_like(x)
        perturbation[:, coordinate] = h
        ux_sum += (
            solution(t, x + perturbation, omega)
            - solution(t, x - perturbation, omega)
        ) / (2.0 * h)
    return np.pi * D / 4.0 * ut - ux_sum


def initial_error(x: np.ndarray, omega: float) -> np.ndarray:
    """Compute u(0,x)-g(x), which is zero for all three phase families."""
    g = np.sin(K * x.sum(axis=1))
    return solution(np.zeros(x.shape[0]), x, omega) - g


def make_table(t: np.ndarray, x: np.ndarray) -> pd.DataFrame:
    """Report PDE and initial-condition errors for the three loop iterations."""
    candidates = {
        "A: static trace (omega=0)": 0.0,
        "B: half-speed wave (omega=0.5)": 0.5,
        "C: constrained wave (omega=1)": 1.0,
    }
    rows = []
    for name, omega in candidates.items():
        residual = analytic_residual(t, x, omega)
        fd_residual = central_difference_residual(t, x, omega)
        trace_error = initial_error(x, omega)
        rows.append(
            {
                "candidate": name,
                "omega": omega,
                "max_abs_pde_residual": np.abs(residual).max(),
                "rms_pde_residual": np.sqrt(np.mean(residual**2)),
                "max_abs_fd_residual": np.abs(fd_residual).max(),
                "max_abs_initial_error": np.abs(trace_error).max(),
            }
        )
    return pd.DataFrame(rows)


def compare_phase_rate_formulations(t: np.ndarray, x: np.ndarray) -> pd.DataFrame:
    """Fit omega by two valid PDE-residual formulations over [0, 2].

    The direct formulation minimizes sampled R_omega values.  The factored
    formulation minimizes the constant multiplier of cos(phase), preserving
    the exact algebraic structure and avoiding phase-dependent weighting.
    """
    direct = minimize_scalar(
        lambda omega: np.mean(analytic_residual(t, x, omega) ** 2),
        bounds=(0.0, 2.0),
        method="bounded",
        options={"xatol": 1.0e-13},
    )
    factored = minimize_scalar(
        lambda omega: (np.pi * D / 4.0 * (omega - 1.0)) ** 2,
        bounds=(0.0, 2.0),
        method="bounded",
        options={"xatol": 1.0e-13},
    )
    return pd.DataFrame(
        [
            {
                "formulation": "direct sampled L2 residual",
                "omega_estimate": direct.x,
                "objective_at_estimate": direct.fun,
            },
            {
                "formulation": "factored phase-coefficient L2",
                "omega_estimate": factored.x,
                "objective_at_estimate": factored.fun,
            },
        ]
    )


def make_plot(t: np.ndarray, x: np.ndarray) -> None:
    """Plot residual behavior and the characteristic invariant for candidate C."""
    omega_values = [0.0, 0.5, 1.0]
    labels = ["A: omega=0", "B: omega=0.5", "C: omega=1"]
    colors = ["#c44e52", "#dd8452", "#4c72b0"]
    time_line = np.linspace(0.0, 1.0, 201)
    x_line = np.zeros((time_line.size, D))
    fig, axes = plt.subplots(1, 2, figsize=(11, 4.2))

    for omega, label, color in zip(omega_values, labels, colors, strict=True):
        axes[0].plot(
            time_line,
            analytic_residual(time_line, x_line, omega),
            label=label,
            color=color,
        )
    axes[0].axhline(0.0, color="black", linewidth=0.8)
    axes[0].set(
        xlabel="t at x=0",
        ylabel=r"R=(pi d/4)u_t-sum_i u_xi",
        title="PDE residual",
    )
    axes[0].legend(fontsize=8)

    rng = np.random.default_rng(SEED)
    x0 = rng.uniform(-1.0, 1.0, size=(1, D))
    t_char = np.linspace(0.0, 1.0, 201)
    # Characteristic through x0 for u_t-c sum_i u_xi=0 has x=x0-c t 1.
    x_char = x0 + (-TRANSPORT_SPEED * t_char[:, None])
    u_char = solution(t_char, x_char, omega=1.0)
    axes[1].plot(t_char, u_char, color="#4c72b0", label="C along characteristic")
    axes[1].axhline(u_char[0], color="black", linestyle="--", linewidth=0.8)
    axes[1].set(
        xlabel="t",
        ylabel="u(t, x0-c t 1)",
        title="Characteristic invariant",
    )
    axes[1].legend(fontsize=8)
    fig.suptitle(r"Final ansatz: u=sin((pi/4)sum_i x_i+t); d=29", fontsize=11)
    fig.tight_layout()
    fig.savefig(OUT / "transport_diagnostics.png", dpi=180)
    plt.close(fig)


def main() -> None:
    """Run deterministic diagnostic calculations and save all artifacts."""
    rng = np.random.default_rng(SEED)
    point_count = 2_000
    t = rng.uniform(0.0, 1.0, size=point_count)
    x = rng.uniform(-1.0, 1.0, size=(point_count, D))
    table = make_table(t, x)
    table.to_csv(OUT / "diagnostics.csv", index=False, float_format="%.12g")
    fits = compare_phase_rate_formulations(t, x)
    fits.to_csv(OUT / "fit_formulations.csv", index=False, float_format="%.12g")
    make_plot(t, x)
    print(table.to_string(index=False))
    print(fits.to_string(index=False))
    print(f"transport speed c = {TRANSPORT_SPEED:.16g}")
    print("Exact symbolic residual factor for C is (pi*d/4)*1-d*(pi/4)=0.")


if __name__ == "__main__":
    main()
