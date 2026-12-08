"""Fit and verify three ansatz iterations for the perforated Poisson problem."""

from __future__ import annotations

import csv
from dataclasses import dataclass
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import sympy as sp
from scipy.optimize import least_squares

MU = 7.0 * np.pi
DISKS = np.array(
    [
        (-0.5, -0.5, 0.1),
        (0.5, 0.5, 0.2),
        (0.5, -0.5, 0.2),
    ]
)
SEED = 20261018
OUTDIR = Path(__file__).resolve().parent


@dataclass(frozen=True)
class Samples:
    interior: np.ndarray
    boundary: np.ndarray


def in_domain(points: np.ndarray) -> np.ndarray:
    """Return whether points lie in the open square outside all closed disks."""
    square = np.all(np.abs(points) < 1.0, axis=1)
    outside = np.ones(len(points), dtype=bool)
    for cx, cy, radius in DISKS:
        outside &= np.sum((points - (cx, cy)) ** 2, axis=1) > radius**2
    return square & outside


def make_samples(rng: np.random.Generator, n_interior: int = 2500) -> Samples:
    """Create deterministic interior collocation and complete boundary samples."""
    accepted: list[np.ndarray] = []
    count = 0
    while count < n_interior:
        batch = rng.uniform(-1.0, 1.0, size=(2 * n_interior, 2))
        valid = batch[in_domain(batch)]
        accepted.append(valid)
        count += len(valid)
    interior = np.vstack(accepted)[:n_interior]

    t = np.linspace(-1.0, 1.0, 251)
    outer = np.vstack(
        [
            np.column_stack((t, np.full_like(t, -1.0))),
            np.column_stack((t, np.full_like(t, 1.0))),
            np.column_stack((np.full_like(t, -1.0), t)),
            np.column_stack((np.full_like(t, 1.0), t)),
        ]
    )
    theta = np.linspace(0.0, 2.0 * np.pi, 361, endpoint=False)
    circles = [
        np.column_stack((cx + radius * np.cos(theta), cy + radius * np.sin(theta)))
        for cx, cy, radius in DISKS
    ]
    return Samples(interior=interior, boundary=np.vstack([outer, *circles]))


def exact_u(points: np.ndarray) -> np.ndarray:
    return np.sin(MU * points[:, 0]) * np.sin(MU * points[:, 1])


def forcing(points: np.ndarray) -> np.ndarray:
    return 2.0 * MU**2 * exact_u(points)


def candidate_u(points: np.ndarray, amplitude: float, kx: float, ky: float) -> np.ndarray:
    return amplitude * np.sin(kx * points[:, 0]) * np.sin(ky * points[:, 1])


def candidate_pde(
    points: np.ndarray, amplitude: float, kx: float, ky: float
) -> np.ndarray:
    return (kx**2 + ky**2) * candidate_u(points, amplitude, kx, ky)


def residual_vector(
    params: np.ndarray,
    samples: Samples,
    symmetric: bool,
    scaled: bool,
) -> np.ndarray:
    if symmetric:
        amplitude, kx = params
        ky = kx
    else:
        amplitude, kx, ky = params
    pde_res = candidate_pde(samples.interior, amplitude, kx, ky) - forcing(
        samples.interior
    )
    if scaled:
        pde_res = pde_res / (2.0 * MU**2)
    boundary_res = candidate_u(samples.boundary, amplitude, kx, ky) - exact_u(
        samples.boundary
    )
    return np.concatenate((pde_res, boundary_res))


def fit_multistart(
    samples: Samples,
    rng: np.random.Generator,
    symmetric: bool,
    scaled: bool,
    robust: bool,
    starts: int = 24,
) -> tuple[np.ndarray, list[dict[str, float]]]:
    """Fit an ansatz from deterministic random starts and retain all outcomes."""
    size = 2 if symmetric else 3
    lower = np.array([0.25] + [0.75 * MU] * (size - 1))
    upper = np.array([1.75] + [1.25 * MU] * (size - 1))
    records: list[dict[str, float]] = []
    best = None
    for start_id in range(starts):
        x0 = rng.uniform(lower, upper)
        result = least_squares(
            residual_vector,
            x0=x0,
            bounds=(lower, upper),
            args=(samples, symmetric, scaled),
            loss="soft_l1" if robust else "linear",
            f_scale=0.02 if robust else 1.0,
            max_nfev=3000,
            xtol=1e-13,
            ftol=1e-13,
            gtol=1e-13,
        )
        fitted = result.x
        kx = fitted[1]
        ky = fitted[1] if symmetric else fitted[2]
        physical_res = residual_vector(fitted, samples, symmetric, scaled=False)
        records.append(
            {
                "start": float(start_id),
                "amplitude": fitted[0],
                "kx_over_mu": kx / MU,
                "ky_over_mu": ky / MU,
                "cost": float(result.cost),
                "physical_residual_rms": float(np.sqrt(np.mean(physical_res**2))),
                "success": float(result.success),
            }
        )
        if best is None or result.cost < best.cost:
            best = result
    assert best is not None
    return best.x, records


def metrics(
    name: str, params: tuple[float, float, float], samples: Samples
) -> dict[str, float | str]:
    amplitude, kx, ky = params
    pde_res = candidate_pde(samples.interior, amplitude, kx, ky) - forcing(
        samples.interior
    )
    boundary_res = candidate_u(samples.boundary, amplitude, kx, ky) - exact_u(
        samples.boundary
    )
    return {
        "iteration": name,
        "amplitude": amplitude,
        "kx_over_mu": kx / MU,
        "ky_over_mu": ky / MU,
        "pde_rmse": float(np.sqrt(np.mean(pde_res**2))),
        "pde_max_abs": float(np.max(np.abs(pde_res))),
        "boundary_rmse": float(np.sqrt(np.mean(boundary_res**2))),
        "boundary_max_abs": float(np.max(np.abs(boundary_res))),
    }


def local_jacobian(samples: Samples, symmetric: bool, scaled: bool) -> np.ndarray:
    """Analytic residual Jacobian at A=1 and all frequencies equal MU."""
    xi = samples.interior[:, 0]
    yi = samples.interior[:, 1]
    xb = samples.boundary[:, 0]
    yb = samples.boundary[:, 1]
    si_x, si_y = np.sin(MU * xi), np.sin(MU * yi)
    sb_x, sb_y = np.sin(MU * xb), np.sin(MU * yb)
    if symmetric:
        pde_a = 2.0 * MU**2 * si_x * si_y
        pde_k = 4.0 * MU * si_x * si_y + 2.0 * MU**2 * (
            xi * np.cos(MU * xi) * si_y + yi * si_x * np.cos(MU * yi)
        )
        boundary_a = sb_x * sb_y
        boundary_k = (
            xb * np.cos(MU * xb) * sb_y + yb * sb_x * np.cos(MU * yb)
        )
        if scaled:
            pde_a /= 2.0 * MU**2
            pde_k /= 2.0 * MU**2
        return np.vstack(
            (
                np.column_stack((pde_a, pde_k)),
                np.column_stack((boundary_a, boundary_k)),
            )
        )
    pde_a = 2.0 * MU**2 * si_x * si_y
    pde_kx = 2.0 * MU * si_x * si_y + 2.0 * MU**2 * (
        xi * np.cos(MU * xi) * si_y
    )
    pde_ky = 2.0 * MU * si_x * si_y + 2.0 * MU**2 * (
        yi * si_x * np.cos(MU * yi)
    )
    boundary_a = sb_x * sb_y
    boundary_kx = xb * np.cos(MU * xb) * sb_y
    boundary_ky = yb * sb_x * np.cos(MU * yb)
    return np.vstack(
        (
            np.column_stack((pde_a, pde_kx, pde_ky)),
            np.column_stack((boundary_a, boundary_kx, boundary_ky)),
        )
    )


def symbolic_verification() -> str:
    x1, x2 = sp.symbols("x_1 x_2", real=True)
    mu = 7 * sp.pi
    u = sp.sin(mu * x1) * sp.sin(mu * x2)
    residual = sp.simplify(-sp.diff(u, x1, 2) - sp.diff(u, x2, 2) - 2 * mu**2 * u)
    return (
        f"u = {sp.sstr(u)}\n"
        f"-Delta(u) - f simplifies to: {sp.sstr(residual)}\n"
        "Boundary trace equals g by direct substitution because u and g are the same expression.\n"
    )


def write_csv(path: Path, records: list[dict[str, float | str]]) -> None:
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(records[0]))
        writer.writeheader()
        writer.writerows(records)


def make_diagnostics(samples: Samples) -> None:
    """Plot exact-candidate parity and spatial numerical residuals."""
    rng = np.random.default_rng(SEED + 1)
    check = make_samples(rng, n_interior=6000)
    predicted_f = candidate_pde(check.interior, 1.0, MU, MU)
    true_f = forcing(check.interior)
    predicted_g = candidate_u(check.boundary, 1.0, MU, MU)
    true_g = exact_u(check.boundary)
    pde_res = predicted_f - true_f

    fig, axes = plt.subplots(1, 3, figsize=(15, 4.5), constrained_layout=True)
    axes[0].scatter(true_f, predicted_f, s=5, alpha=0.35)
    limits = [float(true_f.min()), float(true_f.max())]
    axes[0].plot(limits, limits, "k--", lw=1)
    axes[0].set(xlabel="given f", ylabel="ansatz -Delta u", title="Interior parity")

    axes[1].scatter(true_g, predicted_g, s=5, alpha=0.35, color="tab:orange")
    axes[1].plot([-1, 1], [-1, 1], "k--", lw=1)
    axes[1].set(xlabel="given g", ylabel="ansatz trace", title="Boundary parity")

    color_scale = max(float(np.max(np.abs(pde_res))), np.finfo(float).eps)
    scatter = axes[2].scatter(
        check.interior[:, 0],
        check.interior[:, 1],
        c=pde_res,
        s=6,
        cmap="coolwarm",
        vmin=-color_scale,
        vmax=color_scale,
    )
    axes[2].set(xlabel="$x_1$", ylabel="$x_2$", title="PDE residual")
    axes[2].set_aspect("equal")
    fig.colorbar(scatter, ax=axes[2], label="-Delta u - f")
    fig.suptitle(
        r"Final ansatz: $u=\sin(7\pi x_1)\sin(7\pi x_2)$; "
        r"$A=1$, $k_x=k_y=7\pi$ (no fitted parameters)"
    )
    fig.savefig(OUTDIR / "diagnostics.png", dpi=180)
    plt.close(fig)


def main() -> None:
    rng = np.random.default_rng(SEED)
    samples = make_samples(rng)

    # Iteration 1: three-parameter separable sine, raw least squares.
    fit1, starts1 = fit_multistart(
        samples, rng, symmetric=False, scaled=False, robust=False
    )
    params1 = (float(fit1[0]), float(fit1[1]), float(fit1[2]))

    # Iteration 2: enforce coordinate symmetry; scale PDE units and use robust loss.
    fit2, starts2 = fit_multistart(
        samples, rng, symmetric=True, scaled=True, robust=True
    )
    params2 = (float(fit2[0]), float(fit2[1]), float(fit2[1]))

    # Iteration 3: use the analytic PDE/boundary identity to remove all parameters.
    params3 = (1.0, MU, MU)
    summaries = [
        metrics("1_raw_anisotropic_fit", params1, samples),
        metrics("2_scaled_robust_symmetric_fit", params2, samples),
        metrics("3_exact_parameter_free", params3, samples),
    ]
    write_csv(OUTDIR / "fit_summary.csv", summaries)
    write_csv(
        OUTDIR / "multistart_results.csv",
        [
            {"iteration": "1", **record} for record in starts1
        ]
        + [{"iteration": "2", **record} for record in starts2],
    )
    formulation_diagnostics: list[dict[str, float | str]] = []
    for name, records, symmetric, scaled in (
        ("raw_anisotropic", starts1, False, False),
        ("scaled_robust_symmetric", starts2, True, True),
    ):
        exact_basin = sum(
            abs(record["amplitude"] - 1.0) < 1e-6
            and abs(record["kx_over_mu"] - 1.0) < 1e-6
            and abs(record["ky_over_mu"] - 1.0) < 1e-6
            for record in records
        )
        formulation_diagnostics.append(
            {
                "formulation": name,
                "exact_basin_starts": float(exact_basin),
                "total_starts": float(len(records)),
                "exact_basin_fraction": exact_basin / len(records),
                "local_jacobian_condition": float(
                    np.linalg.cond(local_jacobian(samples, symmetric, scaled))
                ),
            }
        )
    write_csv(OUTDIR / "formulation_diagnostics.csv", formulation_diagnostics)
    (OUTDIR / "symbolic_verification.txt").write_text(
        symbolic_verification(), encoding="utf-8"
    )
    make_diagnostics(samples)


if __name__ == "__main__":
    main()
