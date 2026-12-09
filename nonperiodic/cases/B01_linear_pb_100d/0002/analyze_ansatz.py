"""Reproducible diagnostics for the 100-D Poisson--Boltzmann ansatz.

The three fits deliberately increase model freedom:
1. affine scaling of the prescribed boundary function;
2. addition of polynomial factors that vanish on the unit sphere;
3. nonlinear estimation of the cosine frequency.
"""

from __future__ import annotations

import json
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.optimize import least_squares, minimize_scalar

DIMENSION = 100
SEED = 20261018
HERE = Path(__file__).resolve().parent


def sample_ball(rng: np.random.Generator, count: int, dimension: int) -> np.ndarray:
    """Draw points uniformly by volume from the open unit ball."""
    directions = rng.normal(size=(count, dimension))
    directions /= np.linalg.norm(directions, axis=1, keepdims=True)
    radii = rng.random(count) ** (1.0 / dimension)
    return directions * radii[:, None]


def sample_sphere(rng: np.random.Generator, count: int, dimension: int) -> np.ndarray:
    """Draw points uniformly from the unit sphere."""
    points = rng.normal(size=(count, dimension))
    return points / np.linalg.norm(points, axis=1, keepdims=True)


def cosine_sum(x: np.ndarray, frequency: float = 2.0) -> np.ndarray:
    """Return sum_i cos(frequency*x_i) for every row of x."""
    return np.cos(frequency * x).sum(axis=1)


def target_f(x: np.ndarray) -> np.ndarray:
    """PDE right-hand side."""
    return -5.0 * cosine_sum(x)


def target_g(x: np.ndarray) -> np.ndarray:
    """Dirichlet boundary data."""
    return cosine_sum(x)


def operator_q_cosine_sum(x: np.ndarray, frequency: float = 2.0) -> np.ndarray:
    """Return (Delta-1)[(1-|x|^2) sum_i cos(frequency*x_i)]."""
    q = 1.0 - np.square(x).sum(axis=1)
    s_k = cosine_sum(x, frequency)
    t_k = (x * np.sin(frequency * x)).sum(axis=1)
    return (
        -(frequency**2 + 1.0) * q * s_k
        - 2.0 * x.shape[1] * s_k
        + 4.0 * frequency * t_k
    )


def block_scaled_residual(
    pde_residual: np.ndarray,
    boundary_residual: np.ndarray,
    f_scale: float,
    g_scale: float,
) -> np.ndarray:
    """Give the normalized mean-square PDE and boundary losses equal weight."""
    return np.concatenate(
        [
            pde_residual / (f_scale * np.sqrt(pde_residual.size)),
            boundary_residual / (g_scale * np.sqrt(boundary_residual.size)),
        ]
    )


def fit_linear_families(
    interior: np.ndarray, boundary: np.ndarray
) -> tuple[list[dict[str, float | str]], np.ndarray]:
    """Fit iterations 1 and 2 by block-normalized linear least squares."""
    s_i = cosine_sum(interior)
    s_b = cosine_sum(boundary)
    f_i = target_f(interior)
    g_b = target_g(boundary)
    f_scale = np.sqrt(np.mean(f_i**2))
    g_scale = np.sqrt(np.mean(g_b**2))

    # Iteration 1: u=A*S+B.
    pde_1 = np.column_stack((-5.0 * s_i, -np.ones_like(s_i)))
    boundary_1 = np.column_stack((s_b, np.ones_like(s_b)))
    design_1 = np.vstack(
        (
            pde_1 / (f_scale * np.sqrt(interior.shape[0])),
            boundary_1 / (g_scale * np.sqrt(boundary.shape[0])),
        )
    )
    response = np.concatenate(
        (
            f_i / (f_scale * np.sqrt(interior.shape[0])),
            g_b / (g_scale * np.sqrt(boundary.shape[0])),
        )
    )
    coef_1, *_ = np.linalg.lstsq(design_1, response, rcond=None)
    residual_1 = design_1 @ coef_1 - response

    # Iteration 2: u=A*S+B+C*q+D*q*S.  The last two terms vanish at r=1.
    q_i = 1.0 - np.square(interior).sum(axis=1)
    pde_2 = np.column_stack(
        (
            -5.0 * s_i,
            -np.ones_like(s_i),
            -2.0 * DIMENSION - q_i,
            operator_q_cosine_sum(interior),
        )
    )
    boundary_2 = np.column_stack(
        (s_b, np.ones_like(s_b), np.zeros_like(s_b), np.zeros_like(s_b))
    )
    design_2 = np.vstack(
        (
            pde_2 / (f_scale * np.sqrt(interior.shape[0])),
            boundary_2 / (g_scale * np.sqrt(boundary.shape[0])),
        )
    )
    coef_2, *_ = np.linalg.lstsq(design_2, response, rcond=None)
    residual_2 = design_2 @ coef_2 - response

    rows: list[dict[str, float | str]] = [
        {
            "iteration": "1_affine",
            "formulation": "block_normalized_linear_L2",
            "A": coef_1[0],
            "B": coef_1[1],
            "C": np.nan,
            "D": np.nan,
            "k": 2.0,
            "objective_l2": np.linalg.norm(residual_1),
            "design_condition": np.linalg.cond(design_1),
        },
        {
            "iteration": "2_boundary_vanishing",
            "formulation": "block_normalized_linear_L2",
            "A": coef_2[0],
            "B": coef_2[1],
            "C": coef_2[2],
            "D": coef_2[3],
            "k": 2.0,
            "objective_l2": np.linalg.norm(residual_2),
            "design_condition": np.linalg.cond(design_2),
        },
    ]
    return rows, coef_2


def frequency_residual(
    parameters: np.ndarray,
    interior: np.ndarray,
    boundary: np.ndarray,
    formulation: str,
) -> np.ndarray:
    """Residual for u=A sum_i cos(k*x_i)+B under alternate scalings."""
    a, b, frequency = parameters
    s_i = cosine_sum(interior, frequency)
    s_b = cosine_sum(boundary, frequency)
    pde = -(frequency**2 + 1.0) * a * s_i - b - target_f(interior)
    bdry = a * s_b + b - target_g(boundary)
    if formulation == "raw":
        return np.concatenate(
            [pde / np.sqrt(pde.size), bdry / np.sqrt(bdry.size)]
        )
    if formulation == "block_normalized":
        return block_scaled_residual(
            pde,
            bdry,
            np.sqrt(np.mean(target_f(interior) ** 2)),
            np.sqrt(np.mean(target_g(boundary) ** 2)),
        )
    raise ValueError(f"Unknown formulation: {formulation}")


def fit_frequency_family(
    interior: np.ndarray, boundary: np.ndarray
) -> tuple[list[dict[str, float | str]], np.ndarray]:
    """Iteration 3: compare raw, normalized, and robust nonlinear fits."""
    rows: list[dict[str, float | str]] = []
    best = None
    configurations = [
        ("raw_nonlinear_L2", "raw", "linear"),
        ("block_normalized_nonlinear_L2", "block_normalized", "linear"),
        ("block_normalized_soft_L1", "block_normalized", "soft_l1"),
    ]
    starts = (0.5, 1.25, 2.75, 4.5)
    for label, scaling, loss in configurations:
        fits = []
        for start_frequency in starts:
            fit = least_squares(
                frequency_residual,
                x0=np.array([1.0, 0.0, start_frequency]),
                args=(interior, boundary, scaling),
                bounds=([-10.0, -200.0, 0.2], [10.0, 200.0, 6.0]),
                loss=loss,
                xtol=1e-14,
                ftol=1e-14,
                gtol=1e-14,
                max_nfev=3000,
            )
            fits.append(fit)
        fit = min(fits, key=lambda item: np.linalg.norm(item.fun))
        if label == "block_normalized_nonlinear_L2":
            best = fit.x.copy()
        rows.append(
            {
                "iteration": "3_free_frequency",
                "formulation": label,
                "A": fit.x[0],
                "B": fit.x[1],
                "C": np.nan,
                "D": np.nan,
                "k": fit.x[2],
                "objective_l2": np.linalg.norm(fit.fun),
                "design_condition": np.linalg.cond(fit.jac),
            }
        )
    if best is None:
        raise RuntimeError("Normalized frequency fit was not produced")
    return rows, best


def profile_frequency(
    interior: np.ndarray, boundary: np.ndarray
) -> pd.DataFrame:
    """Profile the normalized objective over frequency, optimizing A and B."""
    f_i = target_f(interior)
    g_b = target_g(boundary)
    f_scale = np.sqrt(np.mean(f_i**2))
    g_scale = np.sqrt(np.mean(g_b**2))
    response = np.concatenate(
        (
            f_i / (f_scale * np.sqrt(interior.shape[0])),
            g_b / (g_scale * np.sqrt(boundary.shape[0])),
        )
    )

    def solve_at(frequency: float) -> tuple[float, float, float]:
        s_i = cosine_sum(interior, frequency)
        s_b = cosine_sum(boundary, frequency)
        design = np.vstack(
            (
                np.column_stack((-(frequency**2 + 1.0) * s_i, -np.ones_like(s_i)))
                / (f_scale * np.sqrt(interior.shape[0])),
                np.column_stack((s_b, np.ones_like(s_b)))
                / (g_scale * np.sqrt(boundary.shape[0])),
            )
        )
        coef, *_ = np.linalg.lstsq(design, response, rcond=None)
        return np.linalg.norm(design @ coef - response), coef[0], coef[1]

    frequencies = np.linspace(0.4, 5.0, 240)
    records = []
    for frequency in frequencies:
        objective, a, b = solve_at(frequency)
        records.append({"k": frequency, "objective_l2": objective, "A": a, "B": b})
    optimum = minimize_scalar(
        lambda frequency: solve_at(frequency)[0],
        bounds=(1.7, 2.3),
        method="bounded",
        options={"xatol": 1e-14},
    )
    objective, a, b = solve_at(optimum.x)
    records.append({"k": optimum.x, "objective_l2": objective, "A": a, "B": b})
    return pd.DataFrame(records).sort_values("k").reset_index(drop=True)


def validate_and_sensitivity(
    interior: np.ndarray, boundary: np.ndarray, best: np.ndarray
) -> tuple[dict[str, float], pd.DataFrame]:
    """Evaluate the exact formula, fitted formula, and small perturbations."""
    exact_pde = -5.0 * cosine_sum(interior) - target_f(interior)
    exact_boundary = cosine_sum(boundary) - target_g(boundary)
    fitted = frequency_residual(best, interior, boundary, "block_normalized")
    metrics = {
        "dimension": DIMENSION,
        "seed": SEED,
        "validation_interior_count": interior.shape[0],
        "validation_boundary_count": boundary.shape[0],
        "exact_max_abs_pde_residual": np.max(np.abs(exact_pde)),
        "exact_rms_pde_residual": np.sqrt(np.mean(exact_pde**2)),
        "exact_max_abs_boundary_residual": np.max(np.abs(exact_boundary)),
        "exact_rms_boundary_residual": np.sqrt(np.mean(exact_boundary**2)),
        "fitted_normalized_residual_l2": np.linalg.norm(fitted),
    }
    cases = {
        "exact": np.array([1.0, 0.0, 2.0]),
        "A_plus_1e-6": np.array([1.0 + 1e-6, 0.0, 2.0]),
        "B_plus_1e-6": np.array([1.0, 1e-6, 2.0]),
        "k_plus_1e-6": np.array([1.0, 0.0, 2.0 + 1e-6]),
        "fitted": best,
    }
    rows = []
    for name, parameters in cases.items():
        residual = frequency_residual(
            parameters, interior, boundary, "block_normalized"
        )
        rows.append(
            {
                "case": name,
                "A": parameters[0],
                "B": parameters[1],
                "k": parameters[2],
                "normalized_residual_l2": np.linalg.norm(residual),
                "normalized_residual_max_abs": np.max(np.abs(residual)),
            }
        )
    return metrics, pd.DataFrame(rows)


def make_plot(profile: pd.DataFrame, sensitivity: pd.DataFrame) -> None:
    """Save frequency-identifiability and local-sensitivity diagnostics."""
    fig, axes = plt.subplots(1, 2, figsize=(11, 4.2))
    axes[0].semilogy(profile["k"], np.maximum(profile["objective_l2"], 1e-16))
    axes[0].axvline(2.0, color="tab:red", linestyle="--", label="exact k=2")
    axes[0].set(xlabel="frequency k", ylabel="profiled normalized L2 objective")
    axes[0].legend()
    axes[0].grid(alpha=0.25)

    perturbed = sensitivity[sensitivity["case"].str.contains("plus")]
    axes[1].bar(perturbed["case"], perturbed["normalized_residual_l2"])
    axes[1].set_yscale("log")
    axes[1].set(ylabel="normalized residual L2", title="Response to +1e-6 perturbation")
    axes[1].tick_params(axis="x", rotation=20)
    axes[1].grid(axis="y", alpha=0.25)
    fig.suptitle(r"Diagnostics for $u=A\sum_i\cos(kx_i)+B$")
    fig.tight_layout()
    fig.savefig(HERE / "ansatz_diagnostics.png", dpi=180)
    plt.close(fig)


def main() -> None:
    """Run all three ansatz iterations and write diagnostics."""
    rng = np.random.default_rng(SEED)
    train_interior = sample_ball(rng, 3500, DIMENSION)
    train_boundary = sample_sphere(rng, 2500, DIMENSION)
    validation_interior = sample_ball(rng, 5000, DIMENSION)
    validation_boundary = sample_sphere(rng, 3500, DIMENSION)

    linear_rows, _ = fit_linear_families(train_interior, train_boundary)
    frequency_rows, best = fit_frequency_family(train_interior, train_boundary)
    fit_results = pd.DataFrame(linear_rows + frequency_rows)
    fit_results.to_csv(HERE / "fit_results.csv", index=False, float_format="%.16g")

    profile = profile_frequency(train_interior, train_boundary)
    profile.to_csv(HERE / "frequency_profile.csv", index=False, float_format="%.16g")
    metrics, sensitivity = validate_and_sensitivity(
        validation_interior, validation_boundary, best
    )
    sensitivity.to_csv(HERE / "sensitivity.csv", index=False, float_format="%.16g")
    (HERE / "validation_metrics.json").write_text(
        json.dumps(metrics, indent=2) + "\n", encoding="utf-8"
    )
    make_plot(profile, sensitivity)
    print(fit_results.to_string(index=False))
    print(json.dumps(metrics, indent=2))


if __name__ == "__main__":
    main()
