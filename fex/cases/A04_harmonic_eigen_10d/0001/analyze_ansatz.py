"""Reproducible comparison of constrained radial ansatzes for the 10-D oscillator.

All quantities use the equation -Delta u + |x|^2 u = gamma u.  The radial
integrals are one dimensional after including the 10-D spherical Jacobian.
"""

from math import gamma, pi
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.integrate import quad
from scipy.optimize import minimize, minimize_scalar

D = 10
OUT = Path(__file__).resolve().parent


def sphere_area(d: int) -> float:
    """Area of the unit sphere in d dimensions."""
    return 2 * pi ** (d / 2) / gamma(d / 2)


def gaussian_energy(a: float) -> float:
    """Rayleigh quotient of normalized exp(-a |x|^2 / 2)."""
    return D / 2 * (a + 1 / a)


def gaussian_local_energy(r: np.ndarray, a: float) -> np.ndarray:
    """(-Delta u + r^2 u)/u for the Gaussian trial state."""
    return D * a + (1 - a**2) * r**2


def quartic_moment(a: float, b: float, power: int) -> float:
    """E[r**power] for normalized exp(-a r^2/2-b r^4), b >= 0."""
    if a <= 0 or b < 0:
        return np.inf

    def integrand(r: float, p: int) -> float:
        return r ** (D - 1 + p) * np.exp(-a * r**2 - 2 * b * r**4)

    denominator = quad(integrand, 0, np.inf, args=(0,), epsabs=1e-11, limit=200)[0]
    numerator = quad(integrand, 0, np.inf, args=(power,), epsabs=1e-11, limit=200)[0]
    return numerator / denominator


def quartic_energy(theta: np.ndarray) -> float:
    """Rayleigh quotient using E[|grad log u|^2+r^2]."""
    a, b = theta
    r2 = quartic_moment(a, b, 2)
    r4 = quartic_moment(a, b, 4)
    r6 = quartic_moment(a, b, 6)
    return a**2 * r2 + 8 * a * b * r4 + 16 * b**2 * r6 + r2


def radial_norm_constant(a: float, b: float = 0.0) -> float:
    """Normalization constant for exp(-a r^2/2-b r^4)."""
    radial = quad(
        lambda r: r ** (D - 1) * np.exp(-a * r**2 - 2 * b * r**4),
        0,
        np.inf,
        epsabs=1e-12,
        limit=200,
    )[0]
    return 1 / np.sqrt(sphere_area(D) * radial)


def main() -> None:
    # Iteration 1: direct Rayleigh-quotient minimization in the Gaussian family.
    direct = minimize_scalar(gaussian_energy, bounds=(0.2, 3.0), method="bounded")

    # Iteration 2: a distinct formulation: weighted collocation of the PDE local
    # energy, fitting both a and gamma.  The weights are the radial probability
    # law at a=1, so the objective has physical support across the wavefunction.
    radii = np.linspace(0, 6.0, 2001)
    weights = radii ** (D - 1) * np.exp(-radii**2)
    weights /= np.trapezoid(weights, radii)

    def collocation_loss(theta: np.ndarray) -> float:
        a, eig = theta
        residual = gaussian_local_energy(radii, a) - eig
        return np.trapezoid(weights * residual**2, radii)

    collocation = minimize(collocation_loss, x0=[0.9, 9.8], method="Nelder-Mead",
                           options={"xatol": 1e-12, "fatol": 1e-12})

    # Iteration 3: test a more flexible, nonnegative quartic-exponent family.
    # It contains the Gaussian at b=0.  Bounds enforce integrability and avoid
    # nonphysical explosive tails.
    quartic = minimize(
        quartic_energy,
        x0=[0.85, 0.03],
        method="L-BFGS-B",
        bounds=[(0.1, 3.0), (0.0, 0.5)],
        options={"ftol": 1e-14, "gtol": 1e-10, "maxiter": 1000},
    )

    rows = [
        {"candidate": "Gaussian: direct Rayleigh", "a": direct.x, "b": 0.0,
         "gamma": direct.fun, "abs_error_vs_10": abs(direct.fun - 10)},
        {"candidate": "Gaussian: weighted local-energy collocation",
         "a": collocation.x[0], "b": 0.0, "gamma": collocation.x[1],
         "abs_error_vs_10": abs(collocation.x[1] - 10)},
        {"candidate": "Quartic exponent: Rayleigh", "a": quartic.x[0],
         "b": quartic.x[1], "gamma": quartic.fun,
         "abs_error_vs_10": abs(quartic.fun - 10)},
    ]
    results = pd.DataFrame(rows)
    results.to_csv(OUT / "candidate_comparison.csv", index=False, float_format="%.12g")

    # Exact normalized candidate, checked independently by a radial quadrature.
    exact_c = np.pi ** (-D / 4)
    norm_check = sphere_area(D) * quad(
        lambda r: r ** (D - 1) * (exact_c * np.exp(-r**2 / 2)) ** 2,
        0, np.inf, epsabs=1e-12, limit=200,
    )[0]
    residual_r = np.linspace(0, 6, 1001)
    exact_residual = gaussian_local_energy(residual_r, 1.0) - 10
    checks = pd.DataFrame([{
        "dimension": D,
        "exact_gamma": 10.0,
        "normalization_quadrature": norm_check,
        "normalization_error": abs(norm_check - 1),
        "max_abs_PDE_residual_over_0_to_6": np.max(np.abs(exact_residual)),
        "u_at_origin": exact_c,
        "normalization_constant_from_radial_integral": radial_norm_constant(1.0),
    }])
    checks.to_csv(OUT / "exact_checks.csv", index=False, float_format="%.16g")

    a_grid = np.linspace(0.35, 2.2, 500)
    fig, ax = plt.subplots(figsize=(6.6, 4.2))
    ax.plot(a_grid, [gaussian_energy(a) for a in a_grid], color="#1769aa", lw=2,
            label=r"$R(a)=5(a+a^{-1})$")
    ax.scatter([direct.x], [direct.fun], color="#d1495b", zorder=3,
               label=fr"minimum: $a={direct.x:.8f}$")
    ax.axhline(10, color="black", ls="--", lw=1, label=r"$gamma=10$")
    ax.set(xlabel=r"Gaussian width $a$", ylabel="Rayleigh quotient", ylim=(9.8, 13.5))
    ax.legend(frameon=False)
    fig.tight_layout()
    fig.savefig(OUT / "gaussian_energy.png", dpi=180)
    plt.close(fig)

    fig, ax = plt.subplots(figsize=(6.6, 4.2))
    for a, label in [(0.9, r"$a=0.9$"), (1.0, r"$a=1$ (final)"), (1.1, r"$a=1.1$")]:
        ax.plot(residual_r, gaussian_local_energy(residual_r, a) - gaussian_energy(a),
                lw=2, label=label)
    ax.axhline(0, color="black", lw=0.8)
    ax.set(xlabel=r"radius $r=\|x\|$", ylabel=r"local energy $-R(a)$")
    ax.legend(frameon=False)
    fig.tight_layout()
    fig.savefig(OUT / "local_energy_residuals.png", dpi=180)
    plt.close(fig)

    print(results.to_string(index=False))
    print(checks.to_string(index=False))


if __name__ == "__main__":
    main()
