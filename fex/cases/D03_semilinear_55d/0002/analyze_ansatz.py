"""Reproducible diagnostics for the exact ansatz of the 55-D PDE."""

from __future__ import annotations

import json
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.optimize import least_squares

D = 55
SEED = 20261018
OUTDIR = Path(__file__).resolve().parent


def c_field(x: np.ndarray) -> np.ndarray:
    """Return C for points whose last axis contains the spatial coordinates."""
    return np.mean(np.cos(x), axis=-1)


def q_field(x: np.ndarray) -> np.ndarray:
    """Return Q for points whose last axis contains the spatial coordinates."""
    return np.sum(np.sin(x) ** 2, axis=-1) / D**2


def candidate(x: np.ndarray, amplitude: float = 1.0, beta: float = 1.0) -> np.ndarray:
    """Parameterized boundary-motivated family A exp(beta C)."""
    return amplitude * np.exp(beta * c_field(x))


def forcing(x: np.ndarray) -> np.ndarray:
    c = c_field(x)
    q = q_field(x)
    return (c - q + 1.0) * np.exp(c) + np.exp(2.0 * c)


def sample_boundary(rng: np.random.Generator, n: int) -> np.ndarray:
    x = rng.uniform(-1.0, 1.0, size=(n, D))
    face_axis = rng.integers(0, D, size=n)
    face_sign = rng.choice(np.array([-1.0, 1.0]), size=n)
    x[np.arange(n), face_axis] = face_sign
    return x


def fit_boundary_family(x: np.ndarray) -> pd.DataFrame:
    c = c_field(x)
    target = np.exp(c)

    # Formulation 1: direct residual in u.
    direct = least_squares(
        lambda theta: np.exp(theta[0] + theta[1] * c) - target,
        x0=np.array([0.2, 0.7]),
        method="trf",
        xtol=1e-14,
        ftol=1e-14,
        gtol=1e-14,
    )

    # Formulation 2: relative residual, reducing scale dependence.
    relative = least_squares(
        lambda theta: np.exp(theta[0] + theta[1] * c) / target - 1.0,
        x0=np.array([0.2, 0.7]),
        method="trf",
        xtol=1e-14,
        ftol=1e-14,
        gtol=1e-14,
    )

    # Formulation 3: log-linear least squares, exact for this family.
    design = np.column_stack([np.ones_like(c), c])
    loglinear, *_ = np.linalg.lstsq(design, np.log(target), rcond=None)

    rows = []
    for name, theta in (
        ("direct-u", direct.x),
        ("relative-u", relative.x),
        ("log-linear", loglinear),
    ):
        pred = np.exp(theta[0] + theta[1] * c)
        jac = np.column_stack([pred, pred * c])
        rows.append(
            {
                "formulation": name,
                "amplitude": float(np.exp(theta[0])),
                "beta": float(theta[1]),
                "boundary_rmse": float(np.sqrt(np.mean((pred - target) ** 2))),
                "jacobian_condition": float(np.linalg.cond(jac)),
            }
        )
    return pd.DataFrame(rows)


def fd_laplacian(x: np.ndarray, h: float) -> np.ndarray:
    """Centered-coordinate finite-difference Laplacian of exp(C)."""
    center = candidate(x)
    laplacian = np.zeros(x.shape[0])
    for axis in range(D):
        xp = x.copy()
        xm = x.copy()
        xp[:, axis] += h
        xm[:, axis] -= h
        laplacian += (candidate(xp) - 2.0 * center + candidate(xm)) / h**2
    return laplacian


def finite_difference_study(x: np.ndarray) -> pd.DataFrame:
    rows = []
    for h in (0.2, 0.1, 0.05, 0.025):
        u = candidate(x)
        residual = -fd_laplacian(x, h) + u + u**2 - forcing(x)
        rows.append(
            {
                "h": h,
                "residual_rmse": float(np.sqrt(np.mean(residual**2))),
                "residual_max_abs": float(np.max(np.abs(residual))),
            }
        )
    frame = pd.DataFrame(rows)
    slope = np.polyfit(np.log(frame["h"]), np.log(frame["residual_rmse"]), 1)[0]
    frame["observed_order_global"] = float(slope)
    return frame


def make_plot(frame: pd.DataFrame) -> None:
    fig, ax = plt.subplots(figsize=(6.0, 4.2))
    ax.loglog(frame["h"], frame["residual_rmse"], "o-", label="RMSE")
    ax.loglog(frame["h"], frame["residual_max_abs"], "s--", label="max |residual|")
    anchor = frame.iloc[1]
    reference = anchor["residual_rmse"] * (frame["h"] / anchor["h"]) ** 2
    ax.loglog(frame["h"], reference, ":", color="black", label=r"$O(h^2)$")
    ax.set_xlabel("centered-difference step h")
    ax.set_ylabel("PDE residual error")
    ax.set_title(r"Ansatz $u=\exp(C)$, $d=55$, no fitted parameters")
    ax.grid(True, which="both", alpha=0.3)
    ax.legend()
    fig.tight_layout()
    fig.savefig(OUTDIR / "fd_residual_convergence.png", dpi=180)
    plt.close(fig)


def main() -> None:
    rng = np.random.default_rng(SEED)
    boundary_x = sample_boundary(rng, 2000)
    fit_table = fit_boundary_family(boundary_x)
    fit_table.to_csv(OUTDIR / "boundary_fit_comparison.csv", index=False)

    # Keep all stencil points inside Omega.
    interior_x = rng.uniform(-0.75, 0.75, size=(300, D))
    fd_table = finite_difference_study(interior_x)
    fd_table.to_csv(OUTDIR / "fd_residuals.csv", index=False)
    make_plot(fd_table)

    c = c_field(interior_x)
    q = q_field(interior_x)
    u = np.exp(c)
    analytic_laplacian = (q - c) * u
    analytic_residual = -analytic_laplacian + u + u**2 - forcing(interior_x)

    diagnostics = {
        "dimension": D,
        "seed": SEED,
        "boundary_sample_count": len(boundary_x),
        "interior_sample_count": len(interior_x),
        "boundary_identity_max_abs": float(
            np.max(np.abs(candidate(boundary_x) - np.exp(c_field(boundary_x))))
        ),
        "analytic_residual_max_abs": float(np.max(np.abs(analytic_residual))),
        "sampled_u_min": float(np.min(u)),
        "sampled_u_max": float(np.max(u)),
        "domainwide_u_lower_bound": float(np.exp(np.cos(1.0))),
        "domainwide_u_upper_bound": float(np.e),
        "fd_observed_order": float(fd_table["observed_order_global"].iloc[0]),
    }
    (OUTDIR / "diagnostics.json").write_text(
        json.dumps(diagnostics, indent=2) + "\n", encoding="utf-8"
    )

    print(fit_table.to_string(index=False))
    print(fd_table.to_string(index=False))
    print(json.dumps(diagnostics, indent=2))


if __name__ == "__main__":
    main()
