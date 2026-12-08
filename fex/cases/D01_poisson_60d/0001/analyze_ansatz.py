"""Reproducible three-stage analysis for the 60D Poisson ansatz."""

from __future__ import annotations

import csv
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

DIM = 60
SEED = 20261018
OUTDIR = Path(__file__).resolve().parent


def sample_boundary(rng: np.random.Generator, n: int) -> np.ndarray:
    """Sample the cube boundary by choosing faces uniformly."""
    x = rng.uniform(-1.0, 1.0, size=(n, DIM))
    faces = rng.integers(0, DIM, size=n)
    signs = rng.choice(np.array([-1.0, 1.0]), size=n)
    x[np.arange(n), faces] = signs
    return x


def boundary_target(x: np.ndarray) -> np.ndarray:
    return 0.5 * np.sum(x * x, axis=1)


def fit_isotropic(
    x_boundary: np.ndarray, formulation: str
) -> tuple[np.ndarray, float, np.ndarray, np.ndarray]:
    """Fit u=a||x||^2+b using the PDE and boundary constraints."""
    r2 = np.sum(x_boundary * x_boundary, axis=1)
    # PDE row is -Delta u = -2*d*a = -d.
    design = np.vstack((np.array([[-2.0 * DIM, 0.0]]), np.c_[r2, np.ones_like(r2)]))
    target = np.r_[-float(DIM), 0.5 * r2]
    if formulation == "direct":
        weights = np.ones(target.size)
    elif formulation == "dimensionless":
        typical_g = (DIM + 2.0) / 6.0
        weights = np.r_[1.0 / DIM, np.full(r2.size, 1.0 / typical_g)]
    else:
        raise ValueError(f"unknown formulation: {formulation}")
    weighted_design = weights[:, None] * design
    weighted_target = weights * target
    coeff, *_ = np.linalg.lstsq(weighted_design, weighted_target, rcond=None)
    condition = float(np.linalg.cond(weighted_design))
    return coeff, condition, design, target


def staged_isotropic(x_boundary: np.ndarray) -> np.ndarray:
    """Use the PDE for curvature, then robustly infer the boundary offset."""
    a = 0.5  # -2*d*a=-d
    r2 = np.sum(x_boundary * x_boundary, axis=1)
    b = float(np.median(boundary_target(x_boundary) - a * r2))
    return np.array([a, b])


def evaluate_isotropic(
    coeff: np.ndarray, x_boundary: np.ndarray
) -> tuple[float, float]:
    a, b = coeff
    r2 = np.sum(x_boundary * x_boundary, axis=1)
    pde_residual = -2.0 * DIM * a + DIM
    boundary_residual = a * r2 + b - 0.5 * r2
    return abs(float(pde_residual)), float(np.max(np.abs(boundary_residual)))


def fit_anisotropic(x_boundary: np.ndarray) -> tuple[np.ndarray, float, int]:
    """Fit u=c+sum_i a_i*x_i^2+sum_i ell_i*x_i."""
    n = x_boundary.shape[0]
    boundary_design = np.c_[np.ones(n), x_boundary * x_boundary, x_boundary]
    # Divide PDE residual by d and boundary residual by a typical |g|.
    typical_g = (DIM + 2.0) / 6.0
    pde_row = np.r_[0.0, np.full(DIM, -2.0 / DIM), np.zeros(DIM)]
    design = np.vstack((pde_row, boundary_design / typical_g))
    target = np.r_[-1.0, boundary_target(x_boundary) / typical_g]
    coeff, *_ = np.linalg.lstsq(design, target, rcond=None)
    return coeff, float(np.linalg.cond(design)), int(np.linalg.matrix_rank(design))


def correction_laplacian_on_diagonal(t: np.ndarray) -> np.ndarray:
    """Laplacian of q=product_i(1-x_i^2) at x=(t,...,t)."""
    return -2.0 * DIM * (1.0 - t * t) ** (DIM - 1)


def fit_boundary_vanishing_correction() -> tuple[float, float, float]:
    """Fit u=||x||^2/2+c*product_i(1-x_i^2) from interior PDE points."""
    # Dense central slice avoids the severe concentration/underflow of q in 60D.
    t = np.linspace(-0.7, 0.7, 281)
    lap_q = correction_laplacian_on_diagonal(t)
    # The base solution exactly matches f, so the correction target is zero.
    design = (-lap_q)[:, None]
    target = np.zeros_like(t)
    coeff, *_ = np.linalg.lstsq(design, target, rcond=None)
    c = float(coeff[0])
    pde_max = float(np.max(np.abs(design[:, 0] * c)))
    curvature = float(2.0 * np.dot(design[:, 0], design[:, 0]))
    return c, pde_max, curvature


def noise_sensitivity(
    design: np.ndarray,
    target: np.ndarray,
    rng: np.random.Generator,
    trials: int = 300,
) -> np.ndarray:
    """Coefficient errors under tiny relative perturbations to all constraints."""
    errors = np.empty((trials, 2))
    scale = np.maximum(np.abs(target), 1.0)
    for k in range(trials):
        noisy = target + rng.normal(0.0, 1e-8, size=target.size) * scale
        coeff, *_ = np.linalg.lstsq(design, noisy, rcond=None)
        errors[k] = coeff - np.array([0.5, 0.0])
    return errors


def main() -> None:
    rng = np.random.default_rng(SEED)
    x_train = sample_boundary(rng, 2400)
    x_test = sample_boundary(rng, 5000)

    rows: list[dict[str, object]] = []
    fit_cache: dict[str, tuple[np.ndarray, np.ndarray, np.ndarray]] = {}
    for formulation in ("direct", "dimensionless"):
        coeff, condition, design, target = fit_isotropic(x_train, formulation)
        pde_max, boundary_max = evaluate_isotropic(coeff, x_test)
        rows.append(
            {
                "iteration": 1,
                "model": "a*||x||^2+b",
                "formulation": formulation,
                "parameters": f"a={coeff[0]:.17g}; b={coeff[1]:.17g}",
                "condition_number": condition,
                "max_pde_residual": pde_max,
                "max_boundary_residual": boundary_max,
            }
        )
        fit_cache[formulation] = (coeff, design, target)

    coeff = staged_isotropic(x_train)
    pde_max, boundary_max = evaluate_isotropic(coeff, x_test)
    rows.append(
        {
            "iteration": 1,
            "model": "a*||x||^2+b",
            "formulation": "staged PDE then median boundary offset",
            "parameters": f"a={coeff[0]:.17g}; b={coeff[1]:.17g}",
            "condition_number": np.nan,
            "max_pde_residual": pde_max,
            "max_boundary_residual": boundary_max,
        }
    )

    coeff_aniso, condition_aniso, rank_aniso = fit_anisotropic(x_train)
    c = coeff_aniso[0]
    a = coeff_aniso[1 : DIM + 1]
    ell = coeff_aniso[DIM + 1 :]
    boundary_prediction = c + x_test**2 @ a + x_test @ ell
    boundary_residual = boundary_prediction - boundary_target(x_test)
    pde_residual = -2.0 * np.sum(a) + DIM
    rows.append(
        {
            "iteration": 2,
            "model": "c+sum(a_i*x_i^2)+sum(ell_i*x_i)",
            "formulation": f"dimensionless joint least squares; rank={rank_aniso}",
            "parameters": (
                f"c={c:.3e}; max|a_i-1/2|={np.max(np.abs(a - 0.5)):.3e}; "
                f"max|ell_i|={np.max(np.abs(ell)):.3e}"
            ),
            "condition_number": condition_aniso,
            "max_pde_residual": abs(float(pde_residual)),
            "max_boundary_residual": float(np.max(np.abs(boundary_residual))),
        }
    )

    correction_c, correction_pde_max, correction_curvature = (
        fit_boundary_vanishing_correction()
    )
    rows.append(
        {
            "iteration": 3,
            "model": "||x||^2/2+c*prod(1-x_i^2)",
            "formulation": "interior PDE on diagonal slice",
            "parameters": f"c={correction_c:.17g}; objective_curvature={correction_curvature:.6g}",
            "condition_number": 1.0,
            "max_pde_residual": correction_pde_max,
            "max_boundary_residual": 0.0,
        }
    )

    csv_path = OUTDIR / "iteration_results.csv"
    with csv_path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)

    # Robustness diagnostics for the two algebraically equivalent joint fits.
    direct_coeff, direct_design, direct_target = fit_cache["direct"]
    dim_coeff, dim_design, dim_target = fit_cache["dimensionless"]
    direct_errors = noise_sensitivity(direct_design, direct_target, rng)
    dim_errors = noise_sensitivity(dim_design, dim_target, rng)
    sensitivity_path = OUTDIR / "sensitivity_summary.csv"
    with sensitivity_path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=[
                "formulation",
                "max_abs_a_error",
                "max_abs_b_error",
                "rms_a_error",
                "rms_b_error",
            ],
        )
        writer.writeheader()
        for formulation, errors in (
            ("direct", direct_errors),
            ("dimensionless", dim_errors),
        ):
            writer.writerow(
                {
                    "formulation": formulation,
                    "max_abs_a_error": np.max(np.abs(errors[:, 0])),
                    "max_abs_b_error": np.max(np.abs(errors[:, 1])),
                    "rms_a_error": np.sqrt(np.mean(errors[:, 0] ** 2)),
                    "rms_b_error": np.sqrt(np.mean(errors[:, 1] ** 2)),
                }
            )

    fig, axes = plt.subplots(1, 3, figsize=(14.5, 4.3))
    axes[0].scatter(
        direct_errors[:, 0], direct_errors[:, 1], s=9, alpha=0.45, label="direct"
    )
    axes[0].scatter(
        dim_errors[:, 0], dim_errors[:, 1], s=9, alpha=0.45, label="dimensionless"
    )
    axes[0].axhline(0.0, color="black", linewidth=0.7)
    axes[0].axvline(0.0, color="black", linewidth=0.7)
    axes[0].set_xlabel("error in a")
    axes[0].set_ylabel("error in b")
    axes[0].set_title("Iteration 1: 1e-8 perturbations")
    axes[0].legend()

    axes[1].plot(np.arange(1, DIM + 1), a - 0.5, ".", label="a_i-1/2")
    axes[1].plot(np.arange(1, DIM + 1), ell, ".", label="ell_i")
    axes[1].axhline(0.0, color="black", linewidth=0.7)
    axes[1].set_xlabel("coordinate i")
    axes[1].set_ylabel("fitted coefficient error")
    axes[1].set_title("Iteration 2: anisotropic fit")
    axes[1].legend()

    c_grid = np.linspace(-0.02, 0.02, 401)
    t = np.linspace(-0.7, 0.7, 281)
    correction_residual = -correction_laplacian_on_diagonal(t)
    objective = np.mean((c_grid[:, None] * correction_residual[None, :]) ** 2, axis=1)
    axes[2].semilogy(c_grid, np.maximum(objective, np.finfo(float).tiny))
    axes[2].axvline(
        correction_c, color="tab:red", linestyle="--", label=f"fit c={correction_c:g}"
    )
    axes[2].set_xlabel("boundary-vanishing correction c")
    axes[2].set_ylabel("mean squared PDE residual")
    axes[2].set_title("Iteration 3: hidden-mode test")
    axes[2].legend()

    fig.suptitle(r"60D Poisson diagnostics; final $u(x)=\frac{1}{2}\|x\|_2^2$")
    fig.tight_layout()
    fig.savefig(OUTDIR / "diagnostics.png", dpi=180)
    plt.close(fig)

    # Exact final checks, kept machine-readable and intentionally independent of samples.
    (OUTDIR / "exact_checks.txt").write_text(
        "Final ansatz: u(x)=0.5*sum_i x_i^2\n"
        "For every i, d2u/dx_i2=1; hence Delta u=60 and -Delta u=-60=f.\n"
        "On every boundary face, u=0.5*sum_i x_i^2=g (indeed, this holds everywhere).\n"
        f"Direct fitted coefficients: {direct_coeff.tolist()}\n"
        f"Dimensionless fitted coefficients: {dim_coeff.tolist()}\n",
        encoding="utf-8",
    )


if __name__ == "__main__":
    main()
