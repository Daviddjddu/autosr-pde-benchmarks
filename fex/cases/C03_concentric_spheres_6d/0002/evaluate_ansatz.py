"""Evaluate three radial ansatz iterations for the 6D committor problem.

The script produces a metrics table and diagnostic plots.  It uses only
deterministic calculations and can be rerun from the problem virtualenv.
"""

from __future__ import annotations

import csv
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from scipy.integrate import cumulative_trapezoid, quad
from scipy.special import expi

HERE = Path(__file__).resolve().parent
R_IN = 0.25
R_OUT = 1.0
D = 6
T = 2.0
K = 10.0  # V = K r^2


def primitive(r: np.ndarray | float) -> np.ndarray | float:
    """Antiderivative of exp(5 r^2) / r^5."""
    r = np.asarray(r)
    z = 5.0 * r**2
    return 0.25 * (25.0 * expi(z) - 5.0 * np.exp(z) / r**2 - np.exp(z) / r**4)


F_IN = float(primitive(R_IN))
F_OUT = float(primitive(R_OUT))
DENOM = F_OUT - F_IN


def q_harmonic(r: np.ndarray) -> np.ndarray:
    """Iteration 1: zero-drift, six-dimensional harmonic profile."""
    return (r ** (2 - D) - R_OUT ** (2 - D)) / (R_IN ** (2 - D) - R_OUT ** (2 - D))


def q_harmonic_derivatives(r: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    den = R_IN ** (2 - D) - R_OUT ** (2 - D)
    qp = (2 - D) * r ** (1 - D) / den
    qpp = (2 - D) * (1 - D) * r ** (-D) / den
    return qp, qpp


def q_exponential(r: np.ndarray) -> np.ndarray:
    """Iteration 2: drift-shaped exponential profile with exact boundaries."""
    e_out = np.exp(5.0 * R_OUT**2)
    return (e_out - np.exp(5.0 * r**2)) / (e_out - np.exp(5.0 * R_IN**2))


def q_exponential_derivatives(r: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    den = np.exp(5.0 * R_OUT**2) - np.exp(5.0 * R_IN**2)
    er = np.exp(5.0 * r**2)
    qp = -10.0 * r * er / den
    qpp = -(10.0 + 100.0 * r**2) * er / den
    return qp, qpp


def q_exact(r: np.ndarray) -> np.ndarray:
    """Iteration 3: exact integrating-factor profile in closed form."""
    return (F_OUT - primitive(r)) / DENOM


def q_exact_derivatives(r: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    # F'(r) = exp(5r^2) r^-5, so derivatives avoid differencing Ei.
    qp = -np.exp(5.0 * r**2) * r**-5 / DENOM
    qpp = -(10.0 * r - 5.0 / r) * np.exp(5.0 * r**2) * r**-5 / DENOM
    return qp, qpp


def radial_pde_residual(r: np.ndarray, qp: np.ndarray, qpp: np.ndarray) -> np.ndarray:
    """Return T(q''+(d-1)q'/r)-2 K r q'."""
    return T * (qpp + (D - 1) * qp / r) - 2.0 * K * r * qp


def q_quadrature(r: float) -> float:
    """Independent adaptive-quadrature form of the exact solution."""
    integrand = lambda s: np.exp(5.0 * s * s) * s**-5
    numerator = quad(integrand, r, R_OUT, epsabs=2e-13, epsrel=2e-13)[0]
    denominator = quad(integrand, R_IN, R_OUT, epsabs=2e-13, epsrel=2e-13)[0]
    return numerator / denominator


def main() -> None:
    r = np.linspace(R_IN, R_OUT, 3001)
    candidates = {
        "harmonic_6d": (q_harmonic(r), *q_harmonic_derivatives(r)),
        "exponential_r2": (q_exponential(r), *q_exponential_derivatives(r)),
        "integrating_factor_exact": (q_exact(r), *q_exact_derivatives(r)),
    }
    q_ref = candidates["integrating_factor_exact"][0]

    rows: list[dict[str, str]] = []
    for name, (q, qp, qpp) in candidates.items():
        residual = radial_pde_residual(r, qp, qpp)
        rows.append(
            {
                "candidate": name,
                "max_abs_pde_residual": f"{np.max(np.abs(residual)):.12e}",
                "rms_pde_residual": f"{np.sqrt(np.mean(residual**2)):.12e}",
                "max_abs_q_error_vs_exact": f"{np.max(np.abs(q - q_ref)):.12e}",
                "q_at_inner": f"{q[0]:.16e}",
                "q_at_outer": f"{q[-1]:.16e}",
                "min_q": f"{np.min(q):.16e}",
                "max_q": f"{np.max(q):.16e}",
                "max_qprime": f"{np.max(qp):.12e}",
            }
        )

    with (HERE / "candidate_metrics.csv").open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=rows[0].keys())
        writer.writeheader()
        writer.writerows(rows)

    # Independent formulation check: closed form versus adaptive quadrature.
    check_r = np.concatenate(
        [
            np.linspace(R_IN, R_OUT, 101),
            R_IN + np.geomspace(1e-12, 1e-3, 20),
            R_OUT - np.geomspace(1e-12, 1e-3, 20),
        ]
    )
    closed = q_exact(check_r)
    quadrature = np.array([q_quadrature(float(x)) for x in check_r])
    check_rows = [
        {
            "quantity": "max_abs_closed_minus_quadrature",
            "value": f"{np.max(np.abs(closed - quadrature)):.12e}",
        },
        {"quantity": "F_inner", "value": f"{F_IN:.16e}"},
        {"quantity": "F_outer", "value": f"{F_OUT:.16e}"},
        {"quantity": "normalization", "value": f"{DENOM:.16e}"},
    ]
    with (HERE / "representation_check.csv").open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=check_rows[0].keys())
        writer.writeheader()
        writer.writerows(check_rows)

    fig, axes = plt.subplots(2, 2, figsize=(10, 7.5), constrained_layout=True)
    colors = ["#4477AA", "#EE7733", "#228833"]
    for (name, (q, qp, qpp)), color in zip(candidates.items(), colors, strict=True):
        residual = radial_pde_residual(r, qp, qpp)
        axes[0, 0].plot(r, q, label=name, color=color)
        axes[0, 1].plot(r, q - q_ref, label=name, color=color)
        axes[1, 0].plot(r, residual, label=name, color=color)
        axes[1, 1].plot(r, qp, label=name, color=color)
    axes[0, 0].set(title="Boundary-satisfying radial candidates", ylabel="q(r)")
    axes[0, 1].set(title="Error relative to exact ansatz", ylabel="q - q_exact")
    axes[1, 0].set(title="Analytic PDE residual", ylabel="L[q]")
    axes[1, 1].set(title="Monotonicity diagnostic", ylabel="dq/dr")
    for ax in axes.flat:
        ax.set_xlabel("r = ||x||")
        ax.grid(alpha=0.25)
    axes[0, 0].legend(fontsize=8)
    fig.suptitle(
        "Final ansatz: q(r)=[F(1)-F(r)]/[F(1)-F(1/4)], "
        "F(r)=25 Ei(5r²)/4-5e^(5r²)/(4r²)-e^(5r²)/(4r⁴)",
        fontsize=10,
    )
    fig.savefig(HERE / "ansatz_diagnostics.png", dpi=180)
    plt.close(fig)

    # A cumulative-trapezoid profile is a third independent numerical sanity check.
    dense_r = np.linspace(R_IN, R_OUT, 200_001)
    integrand = np.exp(5.0 * dense_r**2) * dense_r**-5
    cumulative = cumulative_trapezoid(integrand, dense_r, initial=0.0)
    q_trap = (cumulative[-1] - cumulative) / cumulative[-1]
    max_trap_error = np.max(np.abs(q_exact(dense_r) - q_trap))
    (HERE / "numerical_check.txt").write_text(
        f"max_abs_closed_minus_dense_trapezoid={max_trap_error:.12e}\n",
        encoding="utf-8",
    )

    for row in rows:
        print(row)
    for row in check_rows:
        print(row)
    print(f"max_abs_closed_minus_dense_trapezoid={max_trap_error:.12e}")


if __name__ == "__main__":
    main()
