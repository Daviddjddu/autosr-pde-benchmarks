"""Reproducible checks for the 29-D linear transport ansatz.

The script evaluates three phase-speed candidates, verifies the PDE residual
symbolically, and performs independent finite-difference checks on random
points in the stated cylinder.  It writes a CSV summary and a diagnostic plot.
"""

from __future__ import annotations

from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import sympy as sp

OUT = Path(__file__).resolve().parent
SEED = 20261018
D = 29
K = np.pi / 4


def u(t: np.ndarray | float, x: np.ndarray, omega: float) -> np.ndarray:
    """Phase-only candidate sin(K sum_i x_i + omega t)."""
    return np.sin(K * np.sum(x, axis=-1) + omega * t)


def central_pde_residual(t: float, x: np.ndarray, omega: float, h: float) -> float:
    """Centered finite-difference residual of (pi*d/4)u_t - sum_i u_xi."""
    time_derivative = (u(t + h, x, omega) - u(t - h, x, omega)) / (2 * h)
    space_sum = 0.0
    for i in range(D):
        displacement = np.zeros(D)
        displacement[i] = h
        space_sum += (u(t, x + displacement, omega) - u(t, x - displacement, omega)) / (2 * h)
    return float((np.pi * D / 4) * time_derivative - space_sum)


def symbolic_residual_correct_candidate() -> str:
    """Use s=sum_i x_i to calculate the exact residual symbolically."""
    s, t = sp.symbols("s t", real=True)
    phase = sp.pi * s / 4 + t
    expr = sp.sin(phase)
    # Since ds/dx_i=1, sum_i partial_x_i u = D*partial_s u.
    residual = sp.pi * D / 4 * sp.diff(expr, t) - D * sp.diff(expr, s)
    return str(sp.simplify(sp.trigsimp(residual)))


def main() -> None:
    rng = np.random.default_rng(SEED)
    # The characteristic calculation requires omega = 4K/pi = 1.
    candidates = {
        "correct_transport": 1.0,
        "stationary_initial_extension": 0.0,
        "wrong_transport_sign": -1.0,
    }
    points_t = rng.uniform(1e-4, 1 - 1e-4, 200)
    # Stay h from the boundary for central spatial differences.
    h = 1e-5
    points_x = rng.uniform(-1 + 2 * h, 1 - 2 * h, size=(200, D))
    rows: list[dict[str, float | str]] = []
    for name, omega in candidates.items():
        exact_initial = np.max(np.abs(u(0.0, points_x, omega) - np.sin(K * points_x.sum(axis=1))))
        fd_residuals = np.array(
            [central_pde_residual(float(t), x, omega, h) for t, x in zip(points_t, points_x, strict=True)]
        )
        # Analytically: residual = d*(pi*omega/4 - K)*cos(phase).
        exact_residual_amplitude = abs(D * (np.pi * omega / 4 - K))
        rows.append(
            {
                "candidate": name,
                "omega": omega,
                "max_initial_condition_error": exact_initial,
                "max_abs_fd_pde_residual": np.max(np.abs(fd_residuals)),
                "rms_fd_pde_residual": np.sqrt(np.mean(fd_residuals**2)),
                "analytic_residual_amplitude": exact_residual_amplitude,
                # Derived directly from the shared phase derivative:
                # R=d*(pi*omega/4-K)*cos(K sum_i x_i+omega*t).
                "symbolic_residual": (
                    "0"
                    if omega == 1.0
                    else f"{D * (np.pi * omega / 4 - K):.12g}*cos(phase)"
                ),
            }
        )
    summary = pd.DataFrame(rows)
    assert symbolic_residual_correct_candidate() == "0"
    summary.to_csv(OUT / "candidate_evaluation.csv", index=False)

    # Phase and residual-amplitude diagnostic.  The first panel also makes the
    # exact time shift visually explicit for an admissible one-dimensional slice.
    t_grid = np.linspace(0, 1, 501)
    phase_slice_sum_x = 0.0
    fig, axes = plt.subplots(1, 2, figsize=(12, 4.25))
    for name, omega in candidates.items():
        axes[0].plot(t_grid, np.sin(K * phase_slice_sum_x + omega * t_grid), label=f"{name}: omega={omega:g}")
    axes[0].set(xlabel="t", ylabel=r"u(t, sum x_i=0)", title=r"Candidate phases: u=sin(pi sum x_i/4 + omega t)")
    axes[0].legend(fontsize=8)
    axes[0].grid(alpha=0.3)
    axes[1].bar(summary["candidate"], summary["analytic_residual_amplitude"], color=["#2a9d8f", "#e9c46a", "#e76f51"])
    axes[1].set(ylabel="supremum residual amplitude", title=r"R=(29 pi/4)u_t-sum_i u_xi")
    axes[1].tick_params(axis="x", rotation=18)
    axes[1].grid(axis="y", alpha=0.3)
    fig.tight_layout()
    fig.savefig(OUT / "phase_and_residual_diagnostics.png", dpi=180)
    plt.close(fig)

    correct = summary.loc[summary["candidate"] == "correct_transport"].iloc[0]
    assert correct["max_initial_condition_error"] == 0.0
    assert float(correct["analytic_residual_amplitude"]) == 0.0
    # Centered differences at h=1e-5 should retain ample cancellation accuracy.
    assert float(correct["max_abs_fd_pde_residual"]) < 1e-7


if __name__ == "__main__":
    main()
