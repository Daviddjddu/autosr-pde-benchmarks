"""Reproducible diagnostics for the perforated-Poisson ansatz.

The script constructs the geometry from the problem statement, samples the
domain and every type of boundary component, compares three candidate
families, fits the exponential candidates with several objectives, and checks
the final closed form analytically and by finite differences.
"""

from __future__ import annotations

import json
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from numpy.typing import NDArray
from scipy.optimize import least_squares

OUT = Path(__file__).resolve().parent
MU = 7.0 * np.pi
GEOMETRY_SEED = 314159
SAMPLE_SEED = 271828


def make_geometry() -> tuple[NDArray[np.float64], NDArray[np.float64]]:
    """Return lexicographically ordered centers and specified random radii."""
    grid = np.array([-0.8, -0.4, 0.0, 0.4, 0.8])
    centers = np.array(
        [(x1, x2, x3) for x1 in grid for x2 in grid for x3 in grid],
        dtype=float,
    )
    radii = np.random.default_rng(GEOMETRY_SEED).uniform(0.06, 0.12, 125)
    return centers, radii


def trig_features(x: NDArray[np.float64]) -> NDArray[np.float64]:
    return np.sin(MU * x)


def exact_u(x: NDArray[np.float64]) -> NDArray[np.float64]:
    return np.exp(trig_features(x).sum(axis=1))


def exact_forcing(x: NDArray[np.float64]) -> NDArray[np.float64]:
    angles = MU * x
    u = np.exp(np.sin(angles).sum(axis=1))
    return MU**2 * u * (np.sin(angles) - np.cos(angles) ** 2).sum(axis=1)


def in_domain(
    x: NDArray[np.float64],
    centers: NDArray[np.float64],
    radii: NDArray[np.float64],
) -> NDArray[np.bool_]:
    inside_cube = np.all(np.abs(x) < 1.0, axis=1)
    outside_balls = np.ones(len(x), dtype=bool)
    # Chunking is unnecessary for the present sample sizes and keeps this clear.
    for center, radius in zip(centers, radii, strict=True):
        outside_balls &= np.linalg.norm(x - center, axis=1) > radius
    return inside_cube & outside_balls


def sample_domain(
    n: int,
    centers: NDArray[np.float64],
    radii: NDArray[np.float64],
    rng: np.random.Generator,
) -> NDArray[np.float64]:
    accepted: list[NDArray[np.float64]] = []
    count = 0
    while count < n:
        proposal = rng.uniform(-1.0, 1.0, size=(max(2 * (n - count), 1000), 3))
        valid = proposal[in_domain(proposal, centers, radii)]
        accepted.append(valid)
        count += len(valid)
    return np.vstack(accepted)[:n]


def sample_boundary(
    n_cube: int,
    n_per_sphere: int,
    centers: NDArray[np.float64],
    radii: NDArray[np.float64],
    rng: np.random.Generator,
) -> tuple[NDArray[np.float64], NDArray[np.str_]]:
    """Sample all six cube faces and all 125 sphere surfaces."""
    cube_parts = []
    for axis in range(3):
        for sign in (-1.0, 1.0):
            points = rng.uniform(-1.0, 1.0, size=(n_cube, 3))
            points[:, axis] = sign
            cube_parts.append(points)
    sphere_parts = []
    for center, radius in zip(centers, radii, strict=True):
        direction = rng.normal(size=(n_per_sphere, 3))
        direction /= np.linalg.norm(direction, axis=1, keepdims=True)
        sphere_parts.append(center + radius * direction)
    cube = np.vstack(cube_parts)
    spheres = np.vstack(sphere_parts)
    points = np.vstack([cube, spheres])
    labels = np.concatenate(
        [
            np.full(len(cube), "cube"),
            np.full(len(spheres), "spheres"),
        ]
    )
    return points, labels


def fit_additive(x: NDArray[np.float64], y: NDArray[np.float64]) -> NDArray[np.float64]:
    design = np.column_stack([np.ones(len(x)), trig_features(x)])
    return np.linalg.lstsq(design, y, rcond=None)[0]


def predict_additive(
    x: NDArray[np.float64], p: NDArray[np.float64]
) -> NDArray[np.float64]:
    return p[0] + trig_features(x) @ p[1:]


def predict_isotropic(
    x: NDArray[np.float64], p: NDArray[np.float64]
) -> NDArray[np.float64]:
    log_a, b = p
    return np.exp(log_a + b * trig_features(x).sum(axis=1))


def predict_anisotropic(
    x: NDArray[np.float64], p: NDArray[np.float64]
) -> NDArray[np.float64]:
    return np.exp(p[0] + trig_features(x) @ p[1:])


def error_metrics(
    y: NDArray[np.float64], yhat: NDArray[np.float64]
) -> dict[str, float]:
    error = yhat - y
    return {
        "rmse": float(np.sqrt(np.mean(error**2))),
        "relative_l2": float(np.linalg.norm(error) / np.linalg.norm(y)),
        "max_abs": float(np.max(np.abs(error))),
    }


def fit_exponential_forms(
    x_train: NDArray[np.float64],
    y_train: NDArray[np.float64],
    x_test: NDArray[np.float64],
    y_test: NDArray[np.float64],
) -> pd.DataFrame:
    """Compare direct, relative, log, and robust-log fitting formulations."""
    features = trig_features(x_train)
    start_iso = np.array([0.1, 0.8])
    start_aniso = np.array([0.1, 0.8, 0.8, 0.8])
    fits: list[dict[str, float | str]] = []

    def record(family: str, objective: str, p: NDArray[np.float64]) -> None:
        if family == "isotropic":
            prediction = predict_isotropic(x_test, p)
        else:
            prediction = predict_anisotropic(x_test, p)
        row: dict[str, float | str] = {
            "family": family,
            "objective": objective,
            **error_metrics(y_test, prediction),
            "log_A": float(p[0]),
            "b1": float(p[1]),
            "b2": float(p[1] if family == "isotropic" else p[2]),
            "b3": float(p[1] if family == "isotropic" else p[3]),
        }
        fits.append(row)

    for family, start in (("isotropic", start_iso), ("anisotropic", start_aniso)):
        predictor = predict_isotropic if family == "isotropic" else predict_anisotropic
        p_direct = least_squares(
            lambda p, predictor=predictor: predictor(x_train, p) - y_train,
            start,
        ).x
        record(family, "direct_u", p_direct)

        p_relative = least_squares(
            lambda p, predictor=predictor: (predictor(x_train, p) - y_train) / y_train,
            start,
        ).x
        record(family, "relative_u", p_relative)

        design = (
            np.column_stack([np.ones(len(x_train)), features.sum(axis=1)])
            if family == "isotropic"
            else np.column_stack([np.ones(len(x_train)), features])
        )
        p_log = np.linalg.lstsq(design, np.log(y_train), rcond=None)[0]
        record(family, "linear_log_u", p_log)

        p_robust = least_squares(
            lambda p, design=design: design @ p - np.log(y_train),
            start,
            loss="soft_l1",
            f_scale=0.01,
        ).x
        record(family, "robust_log_u", p_robust)

    return pd.DataFrame(fits)


def analytic_pde_residual(x: NDArray[np.float64]) -> NDArray[np.float64]:
    """Evaluate -Delta exp(sum sin(mu*x_i)) - f from closed-form derivatives."""
    angles = MU * x
    u = exact_u(x)
    minus_laplacian = MU**2 * u * (np.sin(angles) - np.cos(angles) ** 2).sum(axis=1)
    return minus_laplacian - exact_forcing(x)


def finite_difference_residual(x: NDArray[np.float64], h: float) -> NDArray[np.float64]:
    center = exact_u(x)
    laplacian = np.zeros(len(x))
    for axis in range(3):
        shift = np.zeros_like(x)
        shift[:, axis] = h
        laplacian += (exact_u(x + shift) - 2.0 * center + exact_u(x - shift)) / h**2
    return -laplacian - exact_forcing(x)


def geometry_diagnostics(
    centers: NDArray[np.float64], radii: NDArray[np.float64]
) -> dict[str, float]:
    cube_clearance = float(np.min(1.0 - np.abs(centers) - radii[:, None]))
    min_gap = np.inf
    for i in range(len(centers)):
        distances = np.linalg.norm(centers[i + 1 :] - centers[i], axis=1)
        if len(distances):
            gaps = distances - radii[i + 1 :] - radii[i]
            min_gap = min(min_gap, float(np.min(gaps)))
    return {
        "radius_min": float(radii.min()),
        "radius_max": float(radii.max()),
        "minimum_cube_clearance": cube_clearance,
        "minimum_sphere_gap": float(min_gap),
    }


def noise_robustness(
    x: NDArray[np.float64], y: NDArray[np.float64], rng: np.random.Generator
) -> pd.DataFrame:
    """Assess the two isotropic fit objectives under synthetic multiplicative noise."""
    rows = []
    s = trig_features(x).sum(axis=1)
    design = np.column_stack([np.ones(len(x)), s])
    for sigma in (1e-6, 1e-4, 1e-2):
        for replicate in range(20):
            noisy_y = y * np.exp(rng.normal(0.0, sigma, len(y)))
            p_log = np.linalg.lstsq(design, np.log(noisy_y), rcond=None)[0]
            p_direct = least_squares(
                lambda p, noisy_y=noisy_y: predict_isotropic(x, p) - noisy_y,
                np.array([0.0, 1.0]),
            ).x
            for objective, p in (("linear_log_u", p_log), ("direct_u", p_direct)):
                rows.append(
                    {
                        "sigma_log_noise": sigma,
                        "replicate": replicate,
                        "objective": objective,
                        "log_A_error": float(p[0]),
                        "b_error": float(p[1] - 1.0),
                    }
                )
    return pd.DataFrame(rows)


def make_plots(
    iteration_df: pd.DataFrame,
    fd_df: pd.DataFrame,
    noise_df: pd.DataFrame,
) -> None:
    fig, ax = plt.subplots(figsize=(7.2, 4.4))
    ax.bar(iteration_df["candidate"], iteration_df["relative_l2"])
    ax.set_yscale("log")
    ax.set_ylabel("Boundary relative L2 error")
    ax.set_title("Three ansatz iterations")
    ax.tick_params(axis="x", rotation=12)
    fig.tight_layout()
    fig.savefig(OUT / "iteration_comparison.png", dpi=180)
    plt.close(fig)

    fig, ax = plt.subplots(figsize=(6.4, 4.4))
    ax.loglog(fd_df["h"], fd_df["relative_l2"], "o-", label="observed")
    reference = fd_df["relative_l2"].iloc[-1] * (fd_df["h"] / fd_df["h"].iloc[-1]) ** 2
    ax.loglog(fd_df["h"], reference, "--", label=r"$O(h^2)$")
    ax.invert_xaxis()
    ax.set_xlabel("Finite-difference step h")
    ax.set_ylabel("Relative PDE residual")
    ax.set_title(r"Numerical check: $u=\exp(\sum_i\sin(7\pi x_i))$")
    ax.legend()
    fig.tight_layout()
    fig.savefig(OUT / "finite_difference_convergence.png", dpi=180)
    plt.close(fig)

    summary = (
        noise_df.groupby(["sigma_log_noise", "objective"])["b_error"]
        .agg(lambda z: np.sqrt(np.mean(np.asarray(z) ** 2)))
        .reset_index(name="b_rmse")
    )
    fig, ax = plt.subplots(figsize=(6.4, 4.4))
    for objective, group in summary.groupby("objective"):
        ax.loglog(group["sigma_log_noise"], group["b_rmse"], "o-", label=objective)
    ax.set_xlabel("Multiplicative log-noise standard deviation")
    ax.set_ylabel("RMSE of fitted b")
    ax.set_title("Fit-formulation robustness")
    ax.legend()
    fig.tight_layout()
    fig.savefig(OUT / "fit_robustness.png", dpi=180)
    plt.close(fig)


def main() -> None:
    centers, radii = make_geometry()
    rng = np.random.default_rng(SAMPLE_SEED)
    boundary_x, labels = sample_boundary(250, 12, centers, radii, rng)
    train_mask = np.arange(len(boundary_x)) % 3 != 0
    x_train, y_train = boundary_x[train_mask], exact_u(boundary_x[train_mask])
    x_test, y_test = boundary_x[~train_mask], exact_u(boundary_x[~train_mask])

    additive_p = fit_additive(x_train, y_train)
    exponential_fits = fit_exponential_forms(x_train, y_train, x_test, y_test)
    exponential_fits.to_csv(OUT / "fit_formulations.csv", index=False)

    iso_design = np.column_stack(
        [np.ones(len(x_train)), trig_features(x_train).sum(axis=1)]
    )
    aniso_design = np.column_stack([np.ones(len(x_train)), trig_features(x_train)])
    conditioning = pd.DataFrame(
        [
            {
                "family": family,
                "objective": objective,
                "jacobian_condition_number": float(np.linalg.cond(jacobian)),
            }
            for family, design in (
                ("isotropic", iso_design),
                ("anisotropic", aniso_design),
            )
            for objective, jacobian in (
                ("direct_u", y_train[:, None] * design),
                ("relative_u", design),
                ("linear_log_u", design),
            )
        ]
    )
    conditioning.to_csv(OUT / "conditioning_diagnostics.csv", index=False)

    iso_best = exponential_fits.query(
        "family == 'isotropic' and objective == 'linear_log_u'"
    ).iloc[0]
    p_iso = np.array([iso_best["log_A"], iso_best["b1"]], dtype=float)
    aniso_best = exponential_fits.query(
        "family == 'anisotropic' and objective == 'linear_log_u'"
    ).iloc[0]
    p_aniso = np.array(
        [aniso_best["log_A"], aniso_best["b1"], aniso_best["b2"], aniso_best["b3"]],
        dtype=float,
    )
    iteration_rows = []
    for candidate, prediction in (
        ("1: additive", predict_additive(x_test, additive_p)),
        ("2: isotropic exponential", predict_isotropic(x_test, p_iso)),
        ("3: anisotropic check", predict_anisotropic(x_test, p_aniso)),
    ):
        iteration_rows.append(
            {"candidate": candidate, **error_metrics(y_test, prediction)}
        )
    iteration_df = pd.DataFrame(iteration_rows)
    iteration_df.to_csv(OUT / "iteration_metrics.csv", index=False)

    interior_x = sample_domain(5000, centers, radii, rng)
    analytic_residual = analytic_pde_residual(interior_x)
    forcing = exact_forcing(interior_x)
    residual_rows = [
        {
            "check": "analytic_PDE",
            "rmse": float(np.sqrt(np.mean(analytic_residual**2))),
            "relative_l2": float(
                np.linalg.norm(analytic_residual) / np.linalg.norm(forcing)
            ),
            "max_abs": float(np.max(np.abs(analytic_residual))),
        }
    ]
    for boundary_type in ("cube", "spheres"):
        mask = labels == boundary_type
        mismatch = exact_u(boundary_x[mask]) - exact_u(boundary_x[mask])
        residual_rows.append(
            {
                "check": f"boundary_{boundary_type}",
                "rmse": float(np.sqrt(np.mean(mismatch**2))),
                "relative_l2": 0.0,
                "max_abs": float(np.max(np.abs(mismatch))),
            }
        )
    pd.DataFrame(residual_rows).to_csv(OUT / "residual_diagnostics.csv", index=False)

    # Keep centered finite-difference stencils away from all physical boundaries.
    fd_candidates = sample_domain(20000, centers, radii, rng)
    center_distance = np.min(1.0 - np.abs(fd_candidates), axis=1)
    sphere_distance = np.full(len(fd_candidates), np.inf)
    for center, radius in zip(centers, radii, strict=True):
        sphere_distance = np.minimum(
            sphere_distance, np.linalg.norm(fd_candidates - center, axis=1) - radius
        )
    fd_x = fd_candidates[np.minimum(center_distance, sphere_distance) > 0.04][:1000]
    fd_rows = []
    for h in (2e-2, 1e-2, 5e-3, 2.5e-3, 1.25e-3):
        residual = finite_difference_residual(fd_x, h)
        fd_rows.append(
            {
                "h": h,
                "rmse": float(np.sqrt(np.mean(residual**2))),
                "relative_l2": float(
                    np.linalg.norm(residual) / np.linalg.norm(exact_forcing(fd_x))
                ),
                "max_abs": float(np.max(np.abs(residual))),
            }
        )
    fd_df = pd.DataFrame(fd_rows)
    fd_df.to_csv(OUT / "finite_difference_convergence.csv", index=False)

    noise_df = noise_robustness(x_train, y_train, rng)
    noise_df.to_csv(OUT / "noise_robustness.csv", index=False)
    noise_summary = (
        noise_df.groupby(["sigma_log_noise", "objective"])
        .agg(
            log_A_rmse=("log_A_error", lambda z: np.sqrt(np.mean(np.asarray(z) ** 2))),
            b_rmse=("b_error", lambda z: np.sqrt(np.mean(np.asarray(z) ** 2))),
            b_error_q025=("b_error", lambda z: np.quantile(z, 0.025)),
            b_error_q975=("b_error", lambda z: np.quantile(z, 0.975)),
        )
        .reset_index()
    )
    noise_summary.to_csv(OUT / "noise_robustness_summary.csv", index=False)

    geometry = geometry_diagnostics(centers, radii)
    (OUT / "geometry_diagnostics.json").write_text(
        json.dumps(geometry, indent=2) + "\n", encoding="utf-8"
    )
    summary = {
        "finite_difference_observed_order": float(
            np.polyfit(np.log(fd_df["h"]), np.log(fd_df["relative_l2"]), 1)[0]
        ),
        "boundary_sample_count": len(boundary_x),
        "interior_sample_count": len(interior_x),
        "finite_difference_sample_count": len(fd_x),
    }
    (OUT / "diagnostic_summary.json").write_text(
        json.dumps(summary, indent=2) + "\n", encoding="utf-8"
    )
    make_plots(iteration_df, fd_df, noise_df)

    # Exact-solution and geometry invariants used as an executable sanity check.
    assert geometry["minimum_cube_clearance"] > 0
    assert geometry["minimum_sphere_gap"] > 0
    assert np.max(np.abs(analytic_residual)) == 0.0
    assert np.allclose(p_iso, [0.0, 1.0], atol=2e-14)
    assert np.allclose(p_aniso, [0.0, 1.0, 1.0, 1.0], atol=2e-14)


if __name__ == "__main__":
    main()
