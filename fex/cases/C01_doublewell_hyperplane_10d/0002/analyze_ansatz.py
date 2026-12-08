"""Reproducible diagnostics for the 10D double-well committor ansatz.

The script compares three successive boundary-safe constructions:
1. a linear profile;
2. a normalized tanh profile, fitted with several PDE objectives;
3. a normalized exponential-quartic flux, fitted in two formulations.

All reported PDE residuals use R = T*q'' - V_1'*q'.
"""

from __future__ import annotations

import csv
import json
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from scipy.integrate import cumulative_simpson, quad
from scipy.optimize import least_squares, minimize_scalar

WORKDIR = Path(__file__).resolve().parent
TEMPERATURE = 0.2
GRID = np.linspace(-1.0, 1.0, 4001)


def potential_1d(x: np.ndarray | float) -> np.ndarray | float:
    """Return the x1-dependent part of the nondimensional potential."""
    return (np.asarray(x) ** 2 - 1.0) ** 2


def potential_gradient_1d(x: np.ndarray | float) -> np.ndarray | float:
    """Return dV_1/dx1."""
    x_array = np.asarray(x)
    return 4.0 * x_array * (x_array**2 - 1.0)


def linear_profile(x: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Linear boundary interpolant and its first two derivatives."""
    return (x + 1.0) / 2.0, np.full_like(x, 0.5), np.zeros_like(x)


def tanh_profile(
    x: np.ndarray, kappa: float
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Normalized tanh interpolant and its first two derivatives."""
    tanh_k = np.tanh(kappa)
    tanh_kx = np.tanh(kappa * x)
    sech_sq = 1.0 - tanh_kx**2
    q = 0.5 + tanh_kx / (2.0 * tanh_k)
    q_prime = kappa * sech_sq / (2.0 * tanh_k)
    q_second = -(kappa**2) * sech_sq * tanh_kx / tanh_k
    return q, q_prime, q_second


def generator_residual(
    x: np.ndarray, q_prime: np.ndarray, q_second: np.ndarray
) -> np.ndarray:
    """Evaluate T*q'' - V_1'*q'."""
    return TEMPERATURE * q_second - potential_gradient_1d(x) * q_prime


def quartic_flux_profile(
    x: np.ndarray, a: float, b: float
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Profile induced by q' proportional to exp(a*x^4+b*x^2)."""
    exponent = a * x**4 + b * x**2
    # Shifting leaves the normalized profile invariant and avoids overflow.
    flux = np.exp(exponent - np.max(exponent))
    cumulative = cumulative_simpson(flux, x=x, initial=0.0)
    normalization = cumulative[-1]
    q = cumulative / normalization
    q_prime = flux / normalization
    log_flux_prime = 4.0 * a * x**3 + 2.0 * b * x
    q_second = q_prime * log_flux_prime
    return q, q_prime, q_second


def exact_profile(x: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray, float]:
    """Exact quadrature profile and analytic derivatives."""
    # exp((V-1)/T) is algebraically equivalent to exp(V/T), with a safer scale.
    flux = np.exp((potential_1d(x) - 1.0) / TEMPERATURE)
    cumulative = cumulative_simpson(flux, x=x, initial=0.0)
    normalization = cumulative[-1]
    q = cumulative / normalization
    q_prime = flux / normalization
    q_second = q_prime * potential_gradient_1d(x) / TEMPERATURE
    return q, q_prime, q_second, float(normalization)


def residual_metrics(residual: np.ndarray) -> dict[str, float]:
    """Summarize a collocation residual."""
    return {
        "pde_rmse": float(np.sqrt(np.mean(residual**2))),
        "pde_max_abs": float(np.max(np.abs(residual))),
    }


def fit_tanh_profiles(x: np.ndarray) -> dict[str, dict[str, float]]:
    """Fit kappa using direct, scale-free, and minimax PDE objectives."""

    def direct_mean_square(kappa: float) -> float:
        _, first, second = tanh_profile(x, kappa)
        residual = generator_residual(x, first, second)
        return float(np.mean(residual**2))

    def log_flux_mean_square(kappa: float) -> float:
        # T*q''/q' - V' avoids allowing small q' to mask flux-shape errors.
        mismatch = -2.0 * TEMPERATURE * kappa * np.tanh(kappa * x)
        mismatch -= potential_gradient_1d(x)
        return float(np.mean(mismatch**2))

    def direct_max_abs(kappa: float) -> float:
        _, first, second = tanh_profile(x, kappa)
        return float(np.max(np.abs(generator_residual(x, first, second))))

    objectives = {
        "direct_l2": direct_mean_square,
        "log_flux_l2": log_flux_mean_square,
        "direct_linf": direct_max_abs,
    }
    fits: dict[str, dict[str, float]] = {}
    for name, objective in objectives.items():
        result = minimize_scalar(
            objective, bounds=(0.01, 10.0), method="bounded", options={"xatol": 1e-12}
        )
        if not result.success:
            raise RuntimeError(f"tanh optimization failed for {name}: {result.message}")
        fits[name] = {"kappa": float(result.x), "objective": float(result.fun)}
    return fits


def fit_quartic_flux(x: np.ndarray) -> dict[str, dict[str, float | list[float]]]:
    """Fit exponential-quartic flux using direct and log-flux residuals."""

    def direct_residual(parameters: np.ndarray) -> np.ndarray:
        _, first, second = quartic_flux_profile(x, parameters[0], parameters[1])
        return generator_residual(x, first, second)

    def log_flux_residual(parameters: np.ndarray) -> np.ndarray:
        a, b = parameters
        return TEMPERATURE * (4.0 * a * x**3 + 2.0 * b * x) - potential_gradient_1d(x)

    fits: dict[str, dict[str, float | list[float]]] = {}
    for name, residual_function, loss in (
        ("direct_l2", direct_residual, "linear"),
        ("direct_soft_l1", direct_residual, "soft_l1"),
        ("log_flux_l2", log_flux_residual, "linear"),
    ):
        result = least_squares(
            residual_function,
            x0=np.array([1.0, -1.0]),
            loss=loss,
            xtol=1e-14,
            ftol=1e-14,
            gtol=1e-14,
            max_nfev=5000,
        )
        if not result.success:
            raise RuntimeError(f"quartic optimization failed for {name}: {result.message}")
        singular_values = np.linalg.svd(result.jac, compute_uv=False)
        condition = float(singular_values[0] / singular_values[-1])
        fits[name] = {
            "parameters": [float(value) for value in result.x],
            "cost": float(2.0 * result.cost / x.size),
            "jacobian_condition": condition,
        }
    return fits


def quadrature_convergence() -> list[dict[str, float | int]]:
    """Check numerical quadrature against adaptive scalar quadrature."""
    normalization_reference = quad(
        lambda value: np.exp((potential_1d(value) - 1.0) / TEMPERATURE),
        -1.0,
        1.0,
        epsabs=1e-14,
        epsrel=1e-14,
    )[0]
    check_points = np.linspace(-1.0, 1.0, 101)
    q_reference = np.array(
        [
            quad(
                lambda value: np.exp((potential_1d(value) - 1.0) / TEMPERATURE),
                -1.0,
                point,
                epsabs=1e-13,
                epsrel=1e-13,
            )[0]
            / normalization_reference
            for point in check_points
        ]
    )
    rows: list[dict[str, float | int]] = []
    for size in (101, 201, 501, 1001, 2001, 4001):
        grid = np.linspace(-1.0, 1.0, size)
        q_grid, _, _, normalization = exact_profile(grid)
        interpolated = np.interp(check_points, grid, q_grid)
        rows.append(
            {
                "grid_points": size,
                "normalization": normalization,
                "normalization_abs_error": abs(normalization - normalization_reference),
                "q_max_abs_error": float(np.max(np.abs(interpolated - q_reference))),
            }
        )
    return rows


def transverse_check(seed: int = 20261018) -> dict[str, float | int]:
    """Evaluate the analytic 10D residual at random interior locations."""
    rng = np.random.default_rng(seed)
    points = rng.normal(size=(10000, 10))
    points[:, 0] = rng.uniform(-1.0, 1.0, size=points.shape[0])
    x1 = points[:, 0]
    flux = np.exp((potential_1d(x1) - 1.0) / TEMPERATURE)
    normalization = quad(
        lambda value: np.exp((potential_1d(value) - 1.0) / TEMPERATURE),
        -1.0,
        1.0,
    )[0]
    first = flux / normalization
    second = first * potential_gradient_1d(x1) / TEMPERATURE
    # Transverse first and second derivatives are identically zero.
    residual = generator_residual(x1, first, second)
    return {
        "seed": seed,
        "points": points.shape[0],
        "max_abs_10d_residual": float(np.max(np.abs(residual))),
    }


def make_plots(
    x: np.ndarray,
    tanh_kappa: float,
    exact_q: np.ndarray,
    exact_residual: np.ndarray,
) -> None:
    """Save profile comparison and residual diagnostics."""
    linear_q, linear_first, linear_second = linear_profile(x)
    tanh_q, tanh_first, tanh_second = tanh_profile(x, tanh_kappa)
    quartic_q, quartic_first, quartic_second = quartic_flux_profile(x, 5.0, -10.0)

    fig, ax = plt.subplots(figsize=(7.2, 4.8))
    ax.plot(x, linear_q, label="Iteration 1: linear", linestyle="--")
    ax.plot(x, tanh_q, label=rf"Iteration 2: tanh ($\kappa={tanh_kappa:.4f}$)")
    ax.plot(x, quartic_q, label=r"Iteration 3: quartic flux ($a=5,b=-10$)")
    ax.plot(x, exact_q, label="Final exact quadrature", color="black", linewidth=1.5)
    ax.set(xlabel=r"$x_1$", ylabel=r"$q(x_1)$", xlim=(-1.0, 1.0), ylim=(0.0, 1.0))
    ax.grid(alpha=0.25)
    ax.legend(loc="best", fontsize=8)
    fig.tight_layout()
    fig.savefig(WORKDIR / "candidate_profiles.png", dpi=180)
    plt.close(fig)

    residuals = {
        "linear": generator_residual(x, linear_first, linear_second),
        "tanh": generator_residual(x, tanh_first, tanh_second),
        "quartic flux": generator_residual(x, quartic_first, quartic_second),
        "exact analytic": exact_residual,
    }
    fig, ax = plt.subplots(figsize=(7.2, 4.8))
    for name, residual in residuals.items():
        ax.plot(x, residual, label=name)
    ax.set(xlabel=r"$x_1$", ylabel=r"$Tq''-V_1'q'$", xlim=(-1.0, 1.0))
    ax.grid(alpha=0.25)
    ax.legend(loc="best", fontsize=8)
    fig.tight_layout()
    fig.savefig(WORKDIR / "pde_residuals.png", dpi=180)
    plt.close(fig)


def main() -> None:
    """Run all fits and write machine-readable diagnostic artifacts."""
    x = GRID
    exact_q, exact_first, exact_second, normalization = exact_profile(x)
    exact_residual = generator_residual(x, exact_first, exact_second)

    tanh_fits = fit_tanh_profiles(x)
    quartic_fits = fit_quartic_flux(x)
    selected_kappa = tanh_fits["direct_l2"]["kappa"]

    candidates: dict[str, dict[str, float]] = {}
    for name, profile in (
        ("iteration_1_linear", linear_profile(x)),
        ("iteration_2_tanh_direct_l2", tanh_profile(x, selected_kappa)),
        ("iteration_3_quartic_flux", quartic_flux_profile(x, 5.0, -10.0)),
        ("final_exact", (exact_q, exact_first, exact_second)),
    ):
        q, first, second = profile
        metrics = residual_metrics(generator_residual(x, first, second))
        metrics.update(
            {
                "q_min": float(np.min(q)),
                "q_max": float(np.max(q)),
                "min_derivative": float(np.min(first)),
                "max_abs_error_vs_exact": float(np.max(np.abs(q - exact_q))),
            }
        )
        candidates[name] = metrics

    diagnostics = {
        "temperature": TEMPERATURE,
        "beta": 1.0 / TEMPERATURE,
        "shifted_flux_normalization": normalization,
        "unshifted_flux_normalization": normalization * np.exp(1.0 / TEMPERATURE),
        "exact_center_slope": float(exact_first[x.size // 2]),
        "exact_endpoint_slope": float(exact_first[0]),
        "symmetry_max_abs_error": float(np.max(np.abs(exact_q + exact_q[::-1] - 1.0))),
        "tanh_fits": tanh_fits,
        "quartic_fits": quartic_fits,
        "candidate_metrics": candidates,
        "transverse_check": transverse_check(),
    }
    with (WORKDIR / "diagnostics.json").open("w", encoding="utf-8") as handle:
        json.dump(diagnostics, handle, indent=2)

    convergence = quadrature_convergence()
    with (WORKDIR / "quadrature_convergence.csv").open(
        "w", encoding="utf-8", newline=""
    ) as handle:
        writer = csv.DictWriter(handle, fieldnames=list(convergence[0]))
        writer.writeheader()
        writer.writerows(convergence)

    make_plots(x, selected_kappa, exact_q, exact_residual)


if __name__ == "__main__":
    main()
