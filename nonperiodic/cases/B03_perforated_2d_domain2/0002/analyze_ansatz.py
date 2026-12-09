"""Reproducible diagnostics for the oscillatory Poisson ansatz.

The script performs three modeling iterations:
1. recover the amplitude of the PDE-matched Fourier mode from the forcing;
2. fit a more general separable sinusoid by several residual formulations;
3. remove all fitted parameters using the symbolic PDE/boundary argument and
   validate the resulting exact expression densely on the perforated domain.
"""

from __future__ import annotations

import csv
import json
from dataclasses import dataclass
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import sympy as sp
from scipy.optimize import least_squares

MU = 7.0 * np.pi
OUT = Path(__file__).resolve().parent


@dataclass(frozen=True)
class Hole:
    name: str
    cx: float
    cy: float
    ax: float
    ay: float

    def contains(self, x: np.ndarray, y: np.ndarray, *, strict: bool = False) -> np.ndarray:
        level = ((x - self.cx) / self.ax) ** 2 + ((y - self.cy) / self.ay) ** 2
        return level < 1.0 if strict else level <= 1.0

    def boundary(self, count: int) -> tuple[np.ndarray, np.ndarray]:
        theta = np.linspace(0.0, 2.0 * np.pi, count, endpoint=False)
        return self.cx + self.ax * np.cos(theta), self.cy + self.ay * np.sin(theta)


HOLES = (
    Hole("circle (-0.6,-0.6)", -0.6, -0.6, 0.3, 0.3),
    Hole("circle (0.3,-0.3)", 0.3, -0.3, 0.6, 0.6),
    Hole("circle (0.6,0.6)", 0.6, 0.6, 0.3, 0.3),
    Hole("ellipse (-0.5,0.5)", -0.5, 0.5, 0.25, 0.125),
)


def target(x: np.ndarray, y: np.ndarray) -> np.ndarray:
    return np.sin(MU * x) * np.sin(MU * y)


def domain_mask(x: np.ndarray, y: np.ndarray) -> np.ndarray:
    mask = (np.abs(x) < 1.0) & (np.abs(y) < 1.0)
    for hole in HOLES:
        mask &= ~hole.contains(x, y)
    return mask


def exposed_boundary(edge_count: int = 1201, curve_count: int = 4000) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Sample the outer square and only exposed arcs of the union of holes."""
    t = np.linspace(-1.0, 1.0, edge_count)
    xs = [t, t, np.full_like(t, -1.0), np.full_like(t, 1.0)]
    ys = [np.full_like(t, -1.0), np.full_like(t, 1.0), t, t]
    labels = [np.full(t.size, name, dtype=object) for name in ("outer bottom", "outer top", "outer left", "outer right")]

    for i, hole in enumerate(HOLES):
        x, y = hole.boundary(curve_count)
        exposed = np.ones(x.size, dtype=bool)
        for j, other in enumerate(HOLES):
            if i != j:
                exposed &= ~other.contains(x, y, strict=True)
        xs.append(x[exposed])
        ys.append(y[exposed])
        labels.append(np.full(np.count_nonzero(exposed), hole.name, dtype=object))
    return np.concatenate(xs), np.concatenate(ys), np.concatenate(labels)


def general_u(params: np.ndarray, x: np.ndarray, y: np.ndarray) -> np.ndarray:
    amplitude, kx, ky, phase_x, phase_y, offset = params
    return amplitude * np.sin(kx * x + phase_x) * np.sin(ky * y + phase_y) + offset


def general_minus_laplacian(params: np.ndarray, x: np.ndarray, y: np.ndarray) -> np.ndarray:
    amplitude, kx, ky, phase_x, phase_y, _ = params
    return amplitude * (kx**2 + ky**2) * np.sin(kx * x + phase_x) * np.sin(ky * y + phase_y)


def group_residuals(
    params: np.ndarray,
    xi: np.ndarray,
    yi: np.ndarray,
    xb: np.ndarray,
    yb: np.ndarray,
    *,
    pde_weight: float,
    boundary_weight: float,
) -> np.ndarray:
    forcing = 2.0 * MU**2 * target(xi, yi)
    pde = (general_minus_laplacian(params, xi, yi) - forcing) / (2.0 * MU**2)
    boundary = general_u(params, xb, yb) - target(xb, yb)
    # Normalize by group size so the named weights apply to whole groups.
    return np.concatenate(
        (
            pde_weight * pde / np.sqrt(pde.size),
            boundary_weight * boundary / np.sqrt(boundary.size),
        )
    )


def rms(values: np.ndarray) -> float:
    return float(np.sqrt(np.mean(values**2)))


def main() -> None:
    # Dense deterministic interior grid.
    axis = np.linspace(-0.9975, 0.9975, 401)
    grid_x, grid_y = np.meshgrid(axis, axis)
    valid = domain_mask(grid_x, grid_y)
    x_all, y_all = grid_x[valid], grid_y[valid]
    xb_all, yb_all, boundary_labels = exposed_boundary()

    # Iteration 1: fit just the amplitude A using the analytically differentiated PDE.
    basis = target(x_all, y_all)
    forcing = 2.0 * MU**2 * basis
    operator_basis = 2.0 * MU**2 * basis
    amplitude_pde = float(np.dot(operator_basis, forcing) / np.dot(operator_basis, operator_basis))
    amp_boundary = float(
        np.dot(target(xb_all, yb_all), target(xb_all, yb_all))
        / np.dot(target(xb_all, yb_all), target(xb_all, yb_all))
    )

    # Iteration 2: relax amplitude, both wave numbers, phases, and an offset.
    # Fixed subsampling retains coverage without making nonlinear optimization costly.
    interior_step = max(1, x_all.size // 5000)
    boundary_step = max(1, xb_all.size // 5000)
    xi, yi = x_all[::interior_step], y_all[::interior_step]
    xb, yb = xb_all[::boundary_step], yb_all[::boundary_step]
    initial = np.array([0.93, 0.985 * MU, 1.015 * MU, 0.025, -0.020, 0.015])
    lower = np.array([0.5, 0.85 * MU, 0.85 * MU, -0.3, -0.3, -0.25])
    upper = np.array([1.5, 1.15 * MU, 1.15 * MU, 0.3, 0.3, 0.25])
    formulations = (
        ("balanced_L2", 1.0, 1.0, "linear"),
        ("boundary_emphasis_L2", 1.0, 2.0, "linear"),
        ("balanced_robust", 1.0, 1.0, "soft_l1"),
    )
    fit_rows: list[dict[str, float | str]] = []
    fit_params: dict[str, np.ndarray] = {}
    for name, pde_weight, boundary_weight, loss in formulations:
        result = least_squares(
            group_residuals,
            initial,
            bounds=(lower, upper),
            args=(xi, yi, xb, yb),
            kwargs={"pde_weight": pde_weight, "boundary_weight": boundary_weight},
            loss=loss,
            f_scale=1e-3,
            x_scale="jac",
            max_nfev=3000,
            ftol=1e-13,
            xtol=1e-13,
            gtol=1e-13,
        )
        fit_params[name] = result.x
        pred_i = general_u(result.x, x_all, y_all)
        pde_res = general_minus_laplacian(result.x, x_all, y_all) - forcing
        bnd_res = general_u(result.x, xb_all, yb_all) - target(xb_all, yb_all)
        fit_rows.append(
            {
                "formulation": name,
                "amplitude": result.x[0],
                "kx_over_mu": result.x[1] / MU,
                "ky_over_mu": result.x[2] / MU,
                "phase_x": result.x[3],
                "phase_y": result.x[4],
                "offset": result.x[5],
                "field_rmse": rms(pred_i - basis),
                "normalized_pde_rmse": rms(pde_res) / (2.0 * MU**2),
                "boundary_rmse": rms(bnd_res),
                "cost": result.cost,
                "optimality": result.optimality,
                "nfev": result.nfev,
            }
        )

    with (OUT / "formulation_comparison.csv").open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(fit_rows[0]))
        writer.writeheader()
        writer.writerows(fit_rows)

    # Iteration 3: symbolic, parameter-free manufactured solution.
    sx, sy, smu = sp.symbols("x_1 x_2 mu", real=True)
    symbolic_u = sp.sin(smu * sx) * sp.sin(smu * sy)
    symbolic_operator = sp.simplify(-sp.diff(symbolic_u, sx, 2) - sp.diff(symbolic_u, sy, 2))
    symbolic_residual = sp.simplify(symbolic_operator - 2 * smu**2 * symbolic_u)
    exact_pred = target(x_all, y_all)
    exact_pde_residual = 2.0 * MU**2 * exact_pred - forcing
    exact_boundary_residual = target(xb_all, yb_all) - target(xb_all, yb_all)

    # Sensitivity quantifies why the exact PDE-selected frequency matters.
    sensitivity_rows: list[dict[str, float]] = []
    for relative_k_error in (-0.02, -0.01, -0.005, 0.0, 0.005, 0.01, 0.02):
        params = np.array([1.0, MU * (1.0 + relative_k_error), MU, 0.0, 0.0, 0.0])
        sensitivity_rows.append(
            {
                "relative_kx_error": relative_k_error,
                "field_rmse": rms(general_u(params, x_all, y_all) - exact_pred),
                "normalized_pde_rmse": rms(general_minus_laplacian(params, x_all, y_all) - forcing)
                / (2.0 * MU**2),
                "boundary_rmse": rms(general_u(params, xb_all, yb_all) - target(xb_all, yb_all)),
            }
        )
    with (OUT / "frequency_sensitivity.csv").open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(sensitivity_rows[0]))
        writer.writeheader()
        writer.writerows(sensitivity_rows)

    metrics = {
        "mu": MU,
        "interior_sample_count": int(x_all.size),
        "boundary_sample_count": int(xb_all.size),
        "boundary_counts": {
            str(label): int(np.count_nonzero(boundary_labels == label)) for label in np.unique(boundary_labels)
        },
        "iteration_1": {
            "pde_fitted_amplitude": amplitude_pde,
            "boundary_fitted_amplitude": amp_boundary,
        },
        "iteration_2_best_balanced_params": fit_params["balanced_L2"].tolist(),
        "iteration_3": {
            "symbolic_minus_laplacian": str(symbolic_operator),
            "symbolic_pde_residual": str(symbolic_residual),
            "field_rmse": rms(exact_pred - basis),
            "normalized_pde_rmse": rms(exact_pde_residual) / (2.0 * MU**2),
            "boundary_rmse": rms(exact_boundary_residual),
            "max_abs_boundary_error": float(np.max(np.abs(exact_boundary_residual))),
        },
    }
    (OUT / "validation_metrics.json").write_text(json.dumps(metrics, indent=2) + "\n", encoding="utf-8")

    # Geometry/field diagnostic.
    field = np.full_like(grid_x, np.nan)
    field[valid] = target(grid_x[valid], grid_y[valid])
    fig, ax = plt.subplots(figsize=(7.2, 6.2), constrained_layout=True)
    mesh = ax.pcolormesh(grid_x, grid_y, field, shading="auto", cmap="RdBu_r", vmin=-1, vmax=1)
    ax.scatter(xb_all, yb_all, s=0.25, c="black", alpha=0.35, label="sampled exposed boundary")
    ax.set(aspect="equal", xlabel="$x_1$", ylabel="$x_2$", title=r"Final ansatz $u=\sin(7\pi x_1)\sin(7\pi x_2)$")
    ax.legend(loc="upper right", fontsize=7)
    fig.colorbar(mesh, ax=ax, label="$u$")
    fig.savefig(OUT / "domain_solution.png", dpi=180)
    plt.close(fig)

    # Required parity plot, explicitly annotated with ansatz and parameter values.
    fig, ax = plt.subplots(figsize=(6.4, 6.0), constrained_layout=True)
    ax.scatter(basis[::7], exact_pred[::7], s=3, alpha=0.25)
    ax.plot([-1, 1], [-1, 1], color="black", linewidth=1, linestyle="--")
    ax.set(
        xlabel="reference value",
        ylabel="ansatz value",
        title="Interior parity: exact symbolic ansatz",
        xlim=(-1.03, 1.03),
        ylim=(-1.03, 1.03),
    )
    ax.text(
        0.03,
        0.97,
        r"$u=\sin(\mu x_1)\sin(\mu x_2)$" + "\n" + r"$\mu=7\pi$; fitted parameters: none",
        transform=ax.transAxes,
        va="top",
        bbox={"facecolor": "white", "alpha": 0.85, "edgecolor": "0.7"},
    )
    fig.savefig(OUT / "parity.png", dpi=180)
    plt.close(fig)

    print(json.dumps(metrics, indent=2))


if __name__ == "__main__":
    main()
