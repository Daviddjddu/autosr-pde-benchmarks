"""Evaluate successive ansatzes for the perforated-domain Poisson problem."""

from __future__ import annotations

import csv
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import sympy as sp

OUT = Path(__file__).resolve().parent
MU = 7.0 * np.pi


def base(x: np.ndarray, y: np.ndarray) -> np.ndarray:
    """Exact oscillatory factor appearing in both f and g."""
    return np.sin(MU * x) * np.sin(MU * y)


def inside_holes(x: np.ndarray, y: np.ndarray) -> np.ndarray:
    """Return the mask for the union of the three disks and ellipse."""
    disk_1 = (x + 0.6) ** 2 + (y + 0.6) ** 2 <= 0.3**2
    disk_2 = (x - 0.3) ** 2 + (y + 0.3) ** 2 <= 0.6**2
    disk_3 = (x - 0.6) ** 2 + (y - 0.6) ** 2 <= 0.3**2
    ellipse = 16.0 * (x + 0.5) ** 2 + 64.0 * (y - 0.5) ** 2 <= 1.0
    return disk_1 | disk_2 | disk_3 | ellipse


def domain_points(n: int = 251) -> tuple[np.ndarray, np.ndarray]:
    """Sample a regular grid in Omega, excluding all closed holes."""
    axis = np.linspace(-1.0, 1.0, n)
    xx, yy = np.meshgrid(axis, axis)
    keep = ~inside_holes(xx, yy)
    return xx[keep], yy[keep]


def exposed_boundary_points(n_edge: int = 600, n_curve: int = 1200) -> tuple[np.ndarray, np.ndarray]:
    """Sample the square and only the exposed arcs of the hole union."""
    t = np.linspace(-1.0, 1.0, n_edge, endpoint=False)
    xb = [t, np.ones_like(t), -t, -np.ones_like(t)]
    yb = [-np.ones_like(t), t, np.ones_like(t), -t]

    theta = np.linspace(0.0, 2.0 * np.pi, n_curve, endpoint=False)
    curves = [
        (-0.6 + 0.3 * np.cos(theta), -0.6 + 0.3 * np.sin(theta), 0),
        (0.3 + 0.6 * np.cos(theta), -0.3 + 0.6 * np.sin(theta), 1),
        (0.6 + 0.3 * np.cos(theta), 0.6 + 0.3 * np.sin(theta), 2),
        (-0.5 + 0.25 * np.cos(theta), 0.5 + 0.125 * np.sin(theta), 3),
    ]
    predicates = [
        lambda x, y: (x + 0.6) ** 2 + (y + 0.6) ** 2 <= 0.3**2,
        lambda x, y: (x - 0.3) ** 2 + (y + 0.3) ** 2 <= 0.6**2,
        lambda x, y: (x - 0.6) ** 2 + (y - 0.6) ** 2 <= 0.3**2,
        lambda x, y: 16.0 * (x + 0.5) ** 2 + 64.0 * (y - 0.5) ** 2 <= 1.0,
    ]
    for x_curve, y_curve, own in curves:
        covered = np.zeros_like(theta, dtype=bool)
        for index, predicate in enumerate(predicates):
            if index != own:
                covered |= predicate(x_curve, y_curve)
        xb.append(x_curve[~covered])
        yb.append(y_curve[~covered])
    return np.concatenate(xb), np.concatenate(yb)


def weighted_joint(
    pde_design: np.ndarray,
    pde_target: np.ndarray,
    boundary_design: np.ndarray,
    boundary_target: np.ndarray,
) -> tuple[np.ndarray, float]:
    """Fit with equal aggregate weight on normalized PDE and boundary data."""
    matrix = np.vstack(
        [pde_design / np.sqrt(len(pde_target)), boundary_design / np.sqrt(len(boundary_target))]
    )
    target = np.concatenate(
        [pde_target / np.sqrt(len(pde_target)), boundary_target / np.sqrt(len(boundary_target))]
    )
    coefficients, *_ = np.linalg.lstsq(matrix, target, rcond=None)
    return coefficients, float(np.linalg.cond(matrix))


def errors(values: np.ndarray, target: np.ndarray) -> tuple[float, float]:
    residual = values - target
    return float(np.sqrt(np.mean(residual**2))), float(np.max(np.abs(residual)))


def leaf_count(expression: sp.Expr) -> int:
    """Manual tree leaf count from the project convention."""
    if not expression.args:
        return 1
    return 1 + sum(leaf_count(argument) for argument in expression.args)


def main() -> None:
    xi, yi = domain_points()
    xb, yb = exposed_boundary_points()
    target_i = base(xi, yi)  # f/(2 mu^2)
    target_b = base(xb, yb)  # g

    # Iteration 1: a single physics-matched separated mode.
    product_i = target_i[:, None]
    product_b = target_b[:, None]
    a_pde = np.linalg.lstsq(product_i, target_i, rcond=None)[0]
    a_boundary = np.linalg.lstsq(product_b, target_b, rcond=None)[0]
    a_joint, cond_product = weighted_joint(product_i, target_i, product_b, target_b)

    # Iteration 2: the equivalent, but less compact, two-plane-wave basis.
    plane_i = np.column_stack(
        [np.cos(MU * (xi - yi)), np.cos(MU * (xi + yi))]
    )
    plane_b = np.column_stack(
        [np.cos(MU * (xb - yb)), np.cos(MU * (xb + yb))]
    )
    plane_coef, cond_plane = weighted_joint(plane_i, target_i, plane_b, target_b)

    # Iteration 3: test whether boundary-selected harmonic corrections are needed.
    # The PDE annihilates {1, x, y}; only the boundary data can identify them.
    aug_i = np.column_stack([target_i, np.zeros((len(xi), 3))])
    aug_b = np.column_stack([target_b, np.ones_like(xb), xb, yb])
    aug_coef, cond_aug = weighted_joint(aug_i, target_i, aug_b, target_b)
    rank_pde_aug = int(np.linalg.matrix_rank(aug_i))

    candidates = {
        "iteration_1_product": (a_joint[0] * target_i, a_joint[0] * target_b),
        "iteration_2_plane_waves": (plane_i @ plane_coef, plane_b @ plane_coef),
        "iteration_3_augmented": (aug_i @ aug_coef, aug_b @ aug_coef),
    }
    rows: list[dict[str, str | float | int]] = []
    for name, (pde_normalized, boundary_value) in candidates.items():
        pde_rmse_n, pde_max_n = errors(pde_normalized, target_i)
        boundary_rmse, boundary_max = errors(boundary_value, target_b)
        rows.append(
            {
                "candidate": name,
                "normalized_pde_rmse": pde_rmse_n,
                "normalized_pde_max_abs": pde_max_n,
                "physical_pde_rmse": 2.0 * MU**2 * pde_rmse_n,
                "physical_pde_max_abs": 2.0 * MU**2 * pde_max_n,
                "boundary_rmse": boundary_rmse,
                "boundary_max_abs": boundary_max,
            }
        )

    with (OUT / "metrics.csv").open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)

    # Symbolic verification avoids mistaking sampled numerical agreement for proof.
    x, y = sp.symbols("x y", real=True)
    mu = 7 * sp.pi
    u = sp.sin(mu * x) * sp.sin(mu * y)
    forcing = 2 * mu**2 * sp.sin(mu * x) * sp.sin(mu * y)
    symbolic_residual = sp.simplify(-(sp.diff(u, x, 2) + sp.diff(u, y, 2)) - forcing)
    product_leaves = leaf_count(u)
    plane_expression = sp.cos(mu * (x - y)) / 2 - sp.cos(mu * (x + y)) / 2
    plane_leaves = leaf_count(plane_expression)

    # A central-difference check is independent of the symbolic differentiation.
    h = 1.0e-5
    lap_fd = (
        base(xi + h, yi)
        + base(xi - h, yi)
        + base(xi, yi + h)
        + base(xi, yi - h)
        - 4.0 * base(xi, yi)
    ) / h**2
    fd_residual = -lap_fd - 2.0 * MU**2 * target_i

    summary_lines = [
        f"interior_samples={len(xi)}",
        f"boundary_samples={len(xb)}",
        f"iteration_1_A_pde={a_pde[0]:.17g}",
        f"iteration_1_A_boundary={a_boundary[0]:.17g}",
        f"iteration_1_A_joint={a_joint[0]:.17g}",
        f"iteration_1_joint_condition={cond_product:.9g}",
        "iteration_2_coefficients=" + ",".join(f"{value:.17g}" for value in plane_coef),
        f"iteration_2_joint_condition={cond_plane:.9g}",
        "iteration_3_coefficients=" + ",".join(f"{value:.17g}" for value in aug_coef),
        f"iteration_3_joint_condition={cond_aug:.9g}",
        f"iteration_3_pde_only_rank={rank_pde_aug}/4",
        f"symbolic_pde_residual={symbolic_residual}",
        f"product_leaf_count={product_leaves}",
        f"plane_wave_leaf_count={plane_leaves}",
        f"finite_difference_pde_rmse={np.sqrt(np.mean(fd_residual**2)):.9g}",
        f"finite_difference_pde_max_abs={np.max(np.abs(fd_residual)):.9g}",
    ]
    (OUT / "fit_summary.txt").write_text("\n".join(summary_lines) + "\n", encoding="utf-8")

    # Geometry/solution plot: holes are blank and exposed boundary samples are shown.
    axis = np.linspace(-1.0, 1.0, 501)
    xx, yy = np.meshgrid(axis, axis)
    zz = base(xx, yy)
    zz[inside_holes(xx, yy)] = np.nan
    fig, ax = plt.subplots(figsize=(7.2, 6.1), constrained_layout=True)
    image = ax.pcolormesh(xx, yy, zz, shading="auto", cmap="RdBu_r", vmin=-1, vmax=1)
    ax.scatter(xb, yb, s=0.25, c="black", alpha=0.35, rasterized=True)
    ax.set(xlabel="$x_1$", ylabel="$x_2$", aspect="equal", title=r"Final ansatz $u=\sin(7\pi x_1)\sin(7\pi x_2)$")
    fig.colorbar(image, ax=ax, label="$u$")
    fig.savefig(OUT / "solution_geometry.png", dpi=180)
    plt.close(fig)

    # Residual comparison across the three iterations.
    labels = ["Product", "Plane waves", "Product + harmonic"]
    pde_maxima = np.array([float(row["physical_pde_max_abs"]) for row in rows])
    bnd_maxima = np.array([float(row["boundary_max_abs"]) for row in rows])
    floor = 1.0e-16
    positions = np.arange(len(labels))
    fig, ax = plt.subplots(figsize=(7.4, 4.5), constrained_layout=True)
    ax.bar(positions - 0.18, np.maximum(pde_maxima, floor), 0.36, label="PDE max residual")
    ax.bar(positions + 0.18, np.maximum(bnd_maxima, floor), 0.36, label="Boundary max residual")
    ax.set_yscale("log")
    ax.set_xticks(positions, labels)
    ax.set_ylabel("Absolute residual (floor $10^{-16}$)")
    ax.set_title("Successive ansatz diagnostics")
    ax.legend()
    fig.savefig(OUT / "residual_comparison.png", dpi=180)
    plt.close(fig)


if __name__ == "__main__":
    main()
