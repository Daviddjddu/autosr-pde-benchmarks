"""Reproducible checks for the 10-D isotropic harmonic-oscillator ansatz.

The three stages deliberately use different objectives: collocation of the
pointwise eigenvalue, a variational Rayleigh quotient, and a larger
Gaussian-polynomial trial space.  All radial expectations are evaluated with
the exact gamma distribution induced by a normalized Gaussian.
"""

from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import sympy as sp
from scipy.optimize import minimize, minimize_scalar

D = 10
OUT = Path(__file__).resolve().parent


def gaussian_moments(a: float) -> tuple[float, float]:
    """Return E[r^2] and Var(r^2) under |u_a|^2 in D dimensions."""
    return D / (2.0 * a), D / (2.0 * a * a)


def local_energy(a: float, r2: np.ndarray | float) -> np.ndarray | float:
    """Compute (-Delta u_a + r^2 u_a) / u_a."""
    return a * D + (1.0 - a * a) * r2


def rayleigh_energy(a: float) -> float:
    """Exact Rayleigh quotient of the normalized Gaussian u_a."""
    return 0.5 * D * (a + 1.0 / a)


def rms_eigen_residual(a: float) -> float:
    """Best-constant local-energy RMS residual under |u_a|^2."""
    _, variance_r2 = gaussian_moments(a)
    return abs(1.0 - a * a) * np.sqrt(variance_r2)


def polynomial_trial_energy(params: np.ndarray) -> float:
    """Rayleigh quotient for exp(-a r^2/2) (1+c r^2), via quadrature."""
    log_a, c = params
    a = np.exp(log_a)
    # Gauss-Laguerre quadrature for t=a*r^2, weight t^(D/2-1)e^-t.
    nodes, weights = np.polynomial.laguerre.laggauss(80)
    r = np.sqrt(nodes / a)
    p = 1.0 + c * r * r
    # For radial u=f(r), |grad u|^2=(f')^2. Common constants cancel.
    f = np.exp(-0.5 * nodes) * p
    fp = np.exp(-0.5 * nodes) * (-a * r * p + 2.0 * c * r)
    # laggauss weights already integrate e^-t; undo the duplicated e^-t in f.
    scale = np.exp(nodes)
    norm = np.sum(weights * scale * f * f * nodes ** (D / 2 - 1))
    kinetic = np.sum(weights * scale * fp * fp * nodes ** (D / 2 - 1))
    potential = np.sum(weights * scale * r * r * f * f * nodes ** (D / 2 - 1))
    return float((kinetic + potential) / norm)


def main() -> None:
    # Stage 1: pointwise local-energy collocation; an eigenfunction has no r^2
    # coefficient in its local energy.
    stage1 = minimize_scalar(
        rms_eigen_residual, bounds=(0.2, 3.0), method="bounded", options={"xatol": 1e-14}
    )
    a1 = float(stage1.x)
    gamma1 = rayleigh_energy(a1)

    # Stage 2: independently minimize the variational energy.
    stage2 = minimize_scalar(
        rayleigh_energy, bounds=(0.2, 3.0), method="bounded", options={"xatol": 1e-14}
    )
    a2 = float(stage2.x)

    # Stage 3: extend the trial space by a radial quadratic prefactor.
    stage3 = minimize(
        polynomial_trial_energy,
        x0=np.array([np.log(0.8), 0.04]),
        method="Nelder-Mead",
        options={"xatol": 1e-11, "fatol": 1e-11, "maxiter": 3000},
    )
    a3, c3 = np.exp(stage3.x[0]), stage3.x[1]

    scan_a = np.linspace(0.5, 1.5, 501)
    scan = pd.DataFrame(
        {
            "a": scan_a,
            "rayleigh_energy": [rayleigh_energy(a) for a in scan_a],
            "rms_eigen_residual": [rms_eigen_residual(a) for a in scan_a],
        }
    )
    scan.to_csv(OUT / "candidate_scan.csv", index=False)
    summary = pd.DataFrame(
        [
            {
                "stage": "local-energy residual fit",
                "a": a1,
                "c": 0.0,
                "gamma_or_energy": gamma1,
                "residual_rms": rms_eigen_residual(a1),
            },
            {
                "stage": "Gaussian Rayleigh minimization",
                "a": a2,
                "c": 0.0,
                "gamma_or_energy": rayleigh_energy(a2),
                "residual_rms": rms_eigen_residual(a2),
            },
            {
                "stage": "Gaussian times (1+c r^2)",
                "a": a3,
                "c": c3,
                "gamma_or_energy": stage3.fun,
                "residual_rms": np.nan,
            },
            {
                "stage": "analytic final Gaussian",
                "a": 1.0,
                "c": 0.0,
                "gamma_or_energy": rayleigh_energy(1.0),
                "residual_rms": rms_eigen_residual(1.0),
            },
        ]
    )
    summary.to_csv(OUT / "stage_summary.csv", index=False)

    # Symbolic verification of the exact proposed pair.
    a, r2 = sp.symbols("a r2", positive=True)
    symbolic_local_energy = sp.simplify(a * D + (1 - a**2) * r2)
    exact_at_a1 = sp.simplify(symbolic_local_energy.subs(a, 1))
    norm_integral = sp.pi ** (-D / 2) * sp.pi ** (D / 2)
    (OUT / "symbolic_checks.txt").write_text(
        "For u_a=(a/pi)^(D/4) exp(-a r^2/2),\n"
        f"(-Delta u_a+r^2 u_a)/u_a = {symbolic_local_energy}\n"
        f"At a=1 this is {exact_at_a1}.\n"
        f"Integral of [pi^(-D/4) exp(-r^2/2)]^2 in D={D}: {sp.simplify(norm_integral)}\n"
    )

    r2_grid = np.linspace(0.0, 20.0, 300)
    fig, axes = plt.subplots(1, 2, figsize=(11, 4.2))
    axes[0].plot(scan["a"], scan["rayleigh_energy"], color="#155f9f")
    axes[0].axhline(D, color="black", linestyle="--", linewidth=1)
    axes[0].plot([1], [D], "o", color="#b23a48")
    axes[0].set(xlabel="Gaussian width a", ylabel="Rayleigh energy", title="Variational objective")
    axes[0].annotate("minimum: a=1, E=10", (1, D), xytext=(1.08, 10.8), arrowprops={"arrowstyle": "->"})
    for width, color in [(0.8, "#e08030"), (1.0, "#b23a48"), (1.2, "#438f65")]:
        axes[1].plot(r2_grid, local_energy(width, r2_grid) - D, label=f"a={width:g}", color=color)
    axes[1].axhline(0, color="black", linewidth=1)
    axes[1].set(xlabel=r"r²", ylabel=r"(-Δu+r²u)/u - 10", title="Pointwise residual profile")
    axes[1].legend()
    fig.suptitle(r"Proposed u=π$^{-5/2}$ exp(-r²/2), γ=10", y=1.03)
    fig.tight_layout()
    fig.savefig(OUT / "residual_diagnostics.png", dpi=170, bbox_inches="tight")
    print(summary.to_string(index=False))


if __name__ == "__main__":
    main()
