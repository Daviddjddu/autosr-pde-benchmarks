"""Reproducible checks for the 50-D Poisson-Dirichlet ansatz.

The script compares three successively richer forms:
  A: u_c = c ||x||^2
  B: u_c = c ||x||^2, with c inferred from boundary data
  C: u_{c,a} = c ||x||^2 + a prod_i(1-x_i^2)

All calculations use analytic derivatives, so no finite-difference error is
introduced in the PDE residual.  The random interior design is fixed solely
for numerical diagnostic/conditioning checks.
"""

from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

DIMENSION = 50
SEED = 20261018
N_INTERIOR = 2_000
N_BOUNDARY = 1_000
OUT = Path(__file__).resolve().parent


def rhs_for_quadratic(c: float) -> float:
    """Return -Delta(c ||x||^2)."""
    return -2.0 * DIMENSION * c


def boundary_data(x: np.ndarray) -> np.ndarray:
    return 0.5 * np.sum(x * x, axis=1)


def correction_laplacian_negated(x: np.ndarray) -> np.ndarray:
    """Return -Delta prod_i(1-x_i^2), evaluated stably enough for diagnostics."""
    q = 1.0 - x * x
    terms = np.empty_like(q)
    for coordinate in range(DIMENSION):
        terms[:, coordinate] = np.prod(np.delete(q, coordinate, axis=1), axis=1)
    return 2.0 * np.sum(terms, axis=1)


def make_boundary_points(rng: np.random.Generator) -> np.ndarray:
    x = rng.uniform(-1.0, 1.0, size=(N_BOUNDARY, DIMENSION))
    faces = rng.integers(0, DIMENSION, size=N_BOUNDARY)
    signs = rng.choice(np.array([-1.0, 1.0]), size=N_BOUNDARY)
    x[np.arange(N_BOUNDARY), faces] = signs
    return x


def main() -> None:
    rng = np.random.default_rng(SEED)
    interior = rng.uniform(-0.9, 0.9, size=(N_INTERIOR, DIMENSION))
    boundary = make_boundary_points(rng)
    target_rhs = np.full(N_INTERIOR, -float(DIMENSION))

    # Loop A: direct PDE fit in the one-parameter radial quadratic family.
    pde_column = np.full((N_INTERIOR, 1), -2.0 * DIMENSION)
    c_pde = np.linalg.lstsq(pde_column, target_rhs, rcond=None)[0][0]

    # Loop B: independent least-squares recovery using the full boundary data.
    boundary_column = np.sum(boundary * boundary, axis=1, keepdims=True)
    c_boundary = np.linalg.lstsq(boundary_column, boundary_data(boundary), rcond=None)[0][0]

    # Loop C: test whether an arbitrary smooth boundary-vanishing correction is needed.
    correction_column = correction_laplacian_negated(interior)
    design = np.column_stack((np.full(N_INTERIOR, -2.0 * DIMENSION), correction_column))
    c_joint, a_joint = np.linalg.lstsq(design, target_rhs, rcond=None)[0]
    condition_number = np.linalg.cond(design)

    predicted_rhs = np.full(N_INTERIOR, rhs_for_quadratic(c_joint)) + a_joint * correction_column
    pde_residual = predicted_rhs - target_rhs
    boundary_residual = c_joint * np.sum(boundary * boundary, axis=1) - boundary_data(boundary)

    # A dense exact arithmetic-style grid of coefficients documents the unique PDE minimum.
    coefficient_grid = np.linspace(0.45, 0.55, 401)
    loss_grid = (rhs_for_quadratic(coefficient_grid) + DIMENSION) ** 2

    summary = np.array(
        [
            ["direct_PDE_c", c_pde],
            ["boundary_c", c_boundary],
            ["joint_PDE_c", c_joint],
            ["joint_correction_a", a_joint],
            ["max_abs_PDE_residual", np.max(np.abs(pde_residual))],
            ["max_abs_boundary_residual", np.max(np.abs(boundary_residual))],
            ["joint_design_condition_number", condition_number],
            ["correction_column_max_abs", np.max(np.abs(correction_column))],
        ],
        dtype=object,
    )
    np.savetxt(OUT / "fit_summary.csv", summary, delimiter=",", fmt="%s", header="metric,value", comments="")

    fig, axes = plt.subplots(1, 2, figsize=(12, 4.5))
    axes[0].plot(coefficient_grid, loss_grid, color="#2166ac")
    axes[0].axvline(c_pde, color="#b2182b", linestyle="--")
    axes[0].set(xlabel="c", ylabel=r"mean squared PDE residual", title="Loop A: quadratic PDE objective")
    axes[0].text(
        0.452,
        loss_grid.max() * 0.75,
        f"$u=c\\|x\\|^2$\nfit: $c={c_pde:.16g}$",
    )

    axes[1].scatter(target_rhs, predicted_rhs, s=8, alpha=0.45, color="#2166ac")
    axes[1].plot([-50.1, -49.9], [-50.1, -49.9], color="#222222", linewidth=1)
    axes[1].set(xlabel="target $-d$", ylabel="ansatz $-\\Delta u$", title="Loop C: PDE parity check")
    axes[1].text(
        -50.095,
        -49.925,
        rf"$u={c_joint:.16g}\|x\|^2 + ({a_joint:.3g})\prod_i(1-x_i^2)$",
        fontsize=8,
        va="top",
    )
    fig.tight_layout()
    fig.savefig(OUT / "pde_diagnostics.png", dpi=180)
    plt.close(fig)

    print((OUT / "fit_summary.csv").read_text())


if __name__ == "__main__":
    main()
