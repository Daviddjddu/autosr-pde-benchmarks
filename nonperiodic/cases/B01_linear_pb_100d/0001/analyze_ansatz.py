"""Reproducible diagnostics for the 100D Poisson--Boltzmann ansatz.

The script compares three nested candidate families.  All Laplacians are
evaluated analytically; finite differences are used only as an independent
spot check of the final candidate.
"""

from __future__ import annotations

import csv
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

DIMENSION = 100
SEED = 20261018
N_INTERIOR = 4000
N_BOUNDARY = 2000
OUTDIR = Path(__file__).resolve().parent


def sample_ball(rng: np.random.Generator, count: int) -> np.ndarray:
    """Sample uniformly from the unit ball in DIMENSION dimensions."""
    direction = rng.normal(size=(count, DIMENSION))
    direction /= np.linalg.norm(direction, axis=1, keepdims=True)
    radius = rng.random(count) ** (1.0 / DIMENSION)
    return direction * radius[:, None]


def sample_sphere(rng: np.random.Generator, count: int) -> np.ndarray:
    """Sample uniformly from the unit sphere in DIMENSION dimensions."""
    points = rng.normal(size=(count, DIMENSION))
    return points / np.linalg.norm(points, axis=1, keepdims=True)


def s_value(x: np.ndarray) -> np.ndarray:
    return np.cos(2.0 * x).sum(axis=1)


def radial_basis_and_operator(r2: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Return q=(1-r^2, r^2-r^4) and (Delta-1)q in d dimensions."""
    q0 = 1.0 - r2
    q1 = r2 - r2**2
    # Delta r^2 = 2d and Delta r^4 = 4(d+2)r^2.
    lq0 = -2.0 * DIMENSION - q0
    lq1 = 2.0 * DIMENSION - 4.0 * (DIMENSION + 2) * r2 - q1
    return np.column_stack((q0, q1)), np.column_stack((lq0, lq1))


def metrics(values: np.ndarray) -> tuple[float, float]:
    return float(np.sqrt(np.mean(values**2))), float(np.max(np.abs(values)))


def main() -> None:
    rng = np.random.default_rng(SEED)
    interior = sample_ball(rng, N_INTERIOR)
    boundary = sample_sphere(rng, N_BOUNDARY)
    s_int = s_value(interior)
    s_bdy = s_value(boundary)
    r2 = np.sum(interior**2, axis=1)
    _q, lq = radial_basis_and_operator(r2)

    rows: list[dict[str, str | float]] = []

    # Iteration 1: u=a*S.  Fit the PDE in absolute residual form.
    # Residual is -5*a*S - (-5*S).
    a_abs = float(np.linalg.lstsq((-5.0 * s_int)[:, None], -5.0 * s_int, rcond=None)[0][0])
    pde_1 = 5.0 * (1.0 - a_abs) * s_int
    bdy_1 = (a_abs - 1.0) * s_bdy
    pde_rmse, pde_max = metrics(pde_1)
    bdy_rmse, bdy_max = metrics(bdy_1)
    rows.append(
        {
            "iteration": "1: scaled eigenfunction",
            "coefficients": f"a={a_abs:.17g}",
            "pde_rmse": pde_rmse,
            "pde_max_abs": pde_max,
            "boundary_rmse": bdy_rmse,
            "boundary_max_abs": bdy_max,
        }
    )

    # Iteration 2: impose the boundary exactly and test one radial correction.
    # u=S+b(1-r^2); least squares on the PDE requires b=0.
    b_one = float(np.linalg.lstsq(lq[:, :1], np.zeros(N_INTERIOR), rcond=None)[0][0])
    pde_2 = b_one * lq[:, 0]
    bdy_2 = np.zeros(N_BOUNDARY)
    pde_rmse, pde_max = metrics(pde_2)
    bdy_rmse, bdy_max = metrics(bdy_2)
    rows.append(
        {
            "iteration": "2: boundary-safe radial correction",
            "coefficients": f"b={b_one:.17g}",
            "pde_rmse": pde_rmse,
            "pde_max_abs": pde_max,
            "boundary_rmse": bdy_rmse,
            "boundary_max_abs": bdy_max,
        }
    )

    # Iteration 3: broaden to u=S+(1-r^2)(b+c*r^2).  We test both ordinary
    # least squares and row-normalized least squares as a conditioning check.
    bc_abs = np.linalg.lstsq(lq, np.zeros(N_INTERIOR), rcond=None)[0]
    scale = np.linalg.norm(lq, axis=1)
    bc_normalized = np.linalg.lstsq(lq / scale[:, None], np.zeros(N_INTERIOR), rcond=None)[0]
    pde_3 = lq @ bc_abs
    bdy_3 = np.zeros(N_BOUNDARY)
    pde_rmse, pde_max = metrics(pde_3)
    bdy_rmse, bdy_max = metrics(bdy_3)
    rows.append(
        {
            "iteration": "3: two-term radial correction",
            "coefficients": (
                f"b={bc_abs[0]:.17g}; c={bc_abs[1]:.17g}; "
                f"normalized=({bc_normalized[0]:.3g},{bc_normalized[1]:.3g})"
            ),
            "pde_rmse": pde_rmse,
            "pde_max_abs": pde_max,
            "boundary_rmse": bdy_rmse,
            "boundary_max_abs": bdy_max,
        }
    )

    with (OUTDIR / "iteration_metrics.csv").open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=rows[0].keys())
        writer.writeheader()
        writer.writerows(rows)

    # Independent central-difference check of Delta u at well-inside points.
    check_points = interior[np.linalg.norm(interior, axis=1) < 0.98][:30]
    h_values = np.array([1e-3, 3e-4, 1e-4])
    fd_errors = []
    exact_laplacian = -4.0 * s_value(check_points)
    center = s_value(check_points)
    for h in h_values:
        laplacian = np.zeros(len(check_points))
        for coordinate in range(DIMENSION):
            plus = check_points.copy()
            minus = check_points.copy()
            plus[:, coordinate] += h
            minus[:, coordinate] -= h
            laplacian += (s_value(plus) - 2.0 * center + s_value(minus)) / h**2
        fd_errors.append(float(np.max(np.abs(laplacian - exact_laplacian))))

    with (OUTDIR / "finite_difference_check.csv").open("w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle)
        writer.writerow(["step", "max_abs_laplacian_error"])
        writer.writerows(zip(h_values, fd_errors, strict=True))

    # Residual/constraint diagnostic.  Roundoff-sized exact residuals are shown
    # with a floor so the logarithmic axis remains readable.
    labels = [str(row["iteration"]).split(":", maxsplit=1)[0] for row in rows]
    pde_values = np.maximum([float(row["pde_rmse"]) for row in rows], 1e-18)
    boundary_values = np.maximum([float(row["boundary_rmse"]) for row in rows], 1e-18)
    x_positions = np.arange(len(rows))
    width = 0.36
    fig, ax = plt.subplots(figsize=(7.2, 4.5))
    ax.bar(x_positions - width / 2, pde_values, width, label="PDE RMSE")
    ax.bar(x_positions + width / 2, boundary_values, width, label="Boundary RMSE")
    ax.set_yscale("log")
    ax.set_xticks(x_positions, labels)
    ax.set_xlabel("Ansatz iteration")
    ax.set_ylabel("Residual (floor at $10^{-18}$)")
    ax.set_title(r"Final: $u(x)=\sum_{i=1}^{100}\cos(2x_i)$; no fitted parameters")
    ax.legend()
    fig.tight_layout()
    fig.savefig(OUTDIR / "residual_diagnostics.png", dpi=180)
    plt.close(fig)

    print("Iteration metrics")
    for row in rows:
        print(row)
    print(f"condition_number_iteration_3={np.linalg.cond(lq):.8g}")
    print(f"finite_difference_max_errors={fd_errors}")


if __name__ == "__main__":
    main()
