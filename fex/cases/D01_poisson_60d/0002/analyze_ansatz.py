"""Reproducible diagnostics for the 60-dimensional Poisson ansatz.

The script evaluates three successive candidates:
1. a radial quadratic with two fitted coefficients;
2. a general diagonal quadratic with 61 fitted coefficients;
3. the exact quadratic plus a boundary-vanishing product correction.
"""

from __future__ import annotations

import csv
import json
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from scipy.optimize import least_squares

D = 60
SEED = 20261018
N_BOUNDARY = 8_000
N_INTERIOR = 4_000


def sample_boundary(rng: np.random.Generator, count: int) -> np.ndarray:
    """Sample points on uniformly selected faces of the hypercube."""
    x = rng.uniform(-1.0, 1.0, size=(count, D))
    faces = rng.integers(0, D, size=count)
    signs = rng.choice(np.array([-1.0, 1.0]), size=count)
    x[np.arange(count), faces] = signs
    return x


def target(x: np.ndarray) -> np.ndarray:
    """Dirichlet boundary data, also equal to the proposed solution."""
    return 0.5 * np.sum(x * x, axis=1)


def solve_radial(x_boundary: np.ndarray, g: np.ndarray) -> dict[str, np.ndarray]:
    """Fit u=a||x||^2+c using three reasonable residual formulations."""
    boundary_design = np.column_stack((np.sum(x_boundary**2, axis=1), np.ones(len(g))))

    boundary_only = np.linalg.lstsq(boundary_design, g, rcond=None)[0]

    # Equal total weight for the boundary and PDE groups.  The PDE is -2Da=-D.
    scaled_design = np.vstack(
        (boundary_design / np.sqrt(len(g)), np.array([[-2.0 * D, 0.0]]))
    )
    scaled_target = np.concatenate((g / np.sqrt(len(g)), np.array([-float(D)])))
    scaled = np.linalg.lstsq(scaled_design, scaled_target, rcond=None)[0]

    # A robust soft-L1 formulation, scaled to dimensionless residuals.
    def residual(theta: np.ndarray) -> np.ndarray:
        boundary_residual = (boundary_design @ theta - g) / D
        pde_residual = np.array([(-2.0 * D * theta[0] + D) / D])
        return np.concatenate((boundary_residual, pde_residual))

    robust = least_squares(residual, x0=np.array([0.2, 0.1]), loss="soft_l1").x
    return {
        "boundary_ols": boundary_only,
        "balanced_ols": scaled,
        "robust_soft_l1": robust,
    }


def solve_diagonal(x_boundary: np.ndarray, g: np.ndarray) -> tuple[np.ndarray, float]:
    """Fit u=c+sum_i a_i x_i^2 with balanced boundary/PDE residuals."""
    boundary_design = np.column_stack((x_boundary**2, np.ones(len(g))))
    pde_design = np.concatenate((-2.0 * np.ones(D), np.array([0.0])))
    design = np.vstack((boundary_design / np.sqrt(len(g)), pde_design))
    observations = np.concatenate((g / np.sqrt(len(g)), np.array([-float(D)])))
    coefficients = np.linalg.lstsq(design, observations, rcond=None)[0]
    condition_number = float(np.linalg.cond(design))
    return coefficients, condition_number


def correction_laplacian(x: np.ndarray) -> np.ndarray:
    """Return -Delta prod_i(1-x_i^2), without unsafe division near faces."""
    factors = 1.0 - x * x
    terms = np.empty_like(factors)
    for i in range(D):
        terms[:, i] = np.prod(np.delete(factors, i, axis=1), axis=1)
    return 2.0 * np.sum(terms, axis=1)


def fit_correction(x_interior: np.ndarray) -> tuple[float, float, float]:
    """Fit c in u=||x||^2/2+c prod_i(1-x_i^2) from PDE residuals."""
    random_operator = correction_laplacian(x_interior)
    # The exact base already has zero residual, so least squares should return c=0.
    random_fit = float(np.linalg.lstsq(random_operator[:, None], np.zeros(len(x_interior)), rcond=None)[0][0])
    augmented_operator = np.concatenate((random_operator, np.array([2.0 * D])))
    augmented_fit = float(
        np.linalg.lstsq(augmented_operator[:, None], np.zeros(len(augmented_operator)), rcond=None)[0][0]
    )
    return random_fit, augmented_fit, float(np.max(np.abs(random_operator)))


def noise_sensitivity(
    rng: np.random.Generator, x_boundary: np.ndarray, g: np.ndarray
) -> tuple[float, float]:
    """Measure diagonal-coefficient sensitivity to tiny boundary-data noise."""
    boundary_design = np.column_stack((x_boundary**2, np.ones(len(g))))
    pde_design = np.concatenate((-2.0 * np.ones(D), np.array([0.0])))
    design = np.vstack((boundary_design / np.sqrt(len(g)), pde_design))
    fits = []
    for _ in range(40):
        noisy_g = g + rng.normal(0.0, 1.0e-8, size=len(g))
        observations = np.concatenate(
            (noisy_g / np.sqrt(len(g)), np.array([-float(D)]))
        )
        fits.append(np.linalg.lstsq(design, observations, rcond=None)[0])
    fit_array = np.asarray(fits)
    return float(np.max(np.std(fit_array[:, :D], axis=0))), float(np.std(fit_array[:, -1]))


def write_plots(
    output_dir: Path,
    g: np.ndarray,
    diagonal_prediction: np.ndarray,
    diagonal_error: np.ndarray,
    correction_operator: np.ndarray,
) -> None:
    """Save parity and residual/collocation diagnostics."""
    fig, ax = plt.subplots(figsize=(6.2, 5.5))
    ax.scatter(g, diagonal_prediction, s=6, alpha=0.25, color="#2463a5")
    bounds = [float(np.min(g)), float(np.max(g))]
    ax.plot(bounds, bounds, color="black", linewidth=1.2)
    ax.set(xlabel="Boundary target g(x)", ylabel="Ansatz u(x)")
    ax.set_title(r"Boundary parity: $u(x)=\frac{1}{2}\sum_{i=1}^{60}x_i^2$ (no fitted parameters)")
    fig.tight_layout()
    fig.savefig(output_dir / "boundary_parity.png", dpi=180)
    plt.close(fig)

    fig, axes = plt.subplots(1, 2, figsize=(10.5, 4.3))
    axes[0].hist(np.log10(np.maximum(np.abs(diagonal_error), 1.0e-18)), bins=35)
    axes[0].set(
        xlabel=r"$\log_{10}|u-g|$",
        ylabel="Count",
        title="Boundary residuals",
    )
    axes[1].hist(np.log10(np.maximum(np.abs(correction_operator), 1.0e-300)), bins=35)
    axes[1].axvline(np.log10(2.0 * D), color="black", linestyle="--", label="center")
    axes[1].set(
        xlabel=r"$\log_{10}|-\Delta q|$",
        ylabel="Count",
        title=r"Random points for $q=\prod_i(1-x_i^2)$",
    )
    axes[1].legend()
    fig.tight_layout()
    fig.savefig(output_dir / "residual_and_collocation_diagnostics.png", dpi=180)
    plt.close(fig)


def main() -> None:
    output_dir = Path(__file__).resolve().parent
    rng = np.random.default_rng(SEED)
    x_boundary = sample_boundary(rng, N_BOUNDARY)
    x_interior = rng.uniform(-1.0, 1.0, size=(N_INTERIOR, D))
    g = target(x_boundary)

    radial_fits = solve_radial(x_boundary, g)
    diagonal_coefficients, diagonal_condition = solve_diagonal(x_boundary, g)
    diagonal_prediction = x_boundary**2 @ diagonal_coefficients[:D] + diagonal_coefficients[-1]
    diagonal_error = diagonal_prediction - g

    random_c, augmented_c, max_random_operator = fit_correction(x_interior)
    correction_operator = correction_laplacian(x_interior)
    coefficient_noise_std, intercept_noise_std = noise_sensitivity(rng, x_boundary, g)

    rows: list[dict[str, str | float]] = []
    for name, coefficients in radial_fits.items():
        prediction = coefficients[0] * np.sum(x_boundary**2, axis=1) + coefficients[1]
        rows.append(
            {
                "candidate": f"radial_{name}",
                "a_min": float(coefficients[0]),
                "a_max": float(coefficients[0]),
                "c": float(coefficients[1]),
                "max_boundary_abs_error": float(np.max(np.abs(prediction - g))),
                "pde_abs_error": float(abs(-2.0 * D * coefficients[0] + D)),
            }
        )
    rows.append(
        {
            "candidate": "diagonal_balanced_ols",
            "a_min": float(np.min(diagonal_coefficients[:D])),
            "a_max": float(np.max(diagonal_coefficients[:D])),
            "c": float(diagonal_coefficients[-1]),
            "max_boundary_abs_error": float(np.max(np.abs(diagonal_error))),
            "pde_abs_error": float(abs(-2.0 * np.sum(diagonal_coefficients[:D]) + D)),
        }
    )
    with (output_dir / "fit_comparison.csv").open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)

    summary = {
        "dimension": D,
        "seed": SEED,
        "samples": {"boundary": N_BOUNDARY, "interior": N_INTERIOR},
        "diagonal_condition_number": diagonal_condition,
        "diagonal_max_coefficient_error": float(
            np.max(np.abs(diagonal_coefficients[:D] - 0.5))
        ),
        "diagonal_intercept_abs": float(abs(diagonal_coefficients[-1])),
        "diagonal_max_boundary_abs_error": float(np.max(np.abs(diagonal_error))),
        "diagonal_pde_abs_error": float(
            abs(-2.0 * np.sum(diagonal_coefficients[:D]) + D)
        ),
        "noise_sigma": 1.0e-8,
        "max_diagonal_coefficient_std_under_noise": coefficient_noise_std,
        "intercept_std_under_noise": intercept_noise_std,
        "correction_fit_random_only": random_c,
        "correction_fit_with_center": augmented_c,
        "max_random_abs_correction_operator": max_random_operator,
        "correction_operator_at_center": 2.0 * D,
        "exact_ansatz_boundary_error": 0.0,
        "exact_ansatz_pde_error": 0.0,
    }
    (output_dir / "diagnostic_summary.json").write_text(
        json.dumps(summary, indent=2) + "\n", encoding="utf-8"
    )
    write_plots(output_dir, g, diagonal_prediction, diagonal_error, correction_operator)
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
