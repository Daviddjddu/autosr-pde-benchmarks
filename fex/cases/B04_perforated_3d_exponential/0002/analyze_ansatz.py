"""Reproducible diagnostics for the perforated-Poisson ansatz."""

from __future__ import annotations

import csv
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from scipy.optimize import least_squares

SEED = 314159
MU = 7.0 * np.pi
ROOT = Path(__file__).resolve().parent


def geometry() -> tuple[np.ndarray, np.ndarray]:
    """Return the lexicographically ordered centers and prescribed radii."""
    grid = np.array([-0.8, -0.4, 0.0, 0.4, 0.8])
    centers = np.array(
        [(x1, x2, x3) for x1 in grid for x2 in grid for x3 in grid],
        dtype=float,
    )
    radii = np.random.default_rng(SEED).uniform(0.06, 0.12, 125)
    return centers, radii


def sample_boundary(
    rng: np.random.Generator,
    centers: np.ndarray,
    radii: np.ndarray,
    n_cube: int = 3_000,
    n_per_sphere: int = 24,
) -> np.ndarray:
    """Sample all types of connected boundary components."""
    cube = rng.uniform(-1.0, 1.0, size=(n_cube, 3))
    axes = rng.integers(0, 3, n_cube)
    signs = rng.choice(np.array([-1.0, 1.0]), n_cube)
    cube[np.arange(n_cube), axes] = signs

    directions = rng.normal(size=(len(centers), n_per_sphere, 3))
    directions /= np.linalg.norm(directions, axis=2, keepdims=True)
    spheres = centers[:, None, :] + radii[:, None, None] * directions
    return np.vstack((cube, spheres.reshape(-1, 3)))


def sample_interior(
    rng: np.random.Generator,
    centers: np.ndarray,
    radii: np.ndarray,
    n: int = 20_000,
) -> np.ndarray:
    """Rejection-sample points in the perforated cube."""
    accepted: list[np.ndarray] = []
    count = 0
    while count < n:
        trial = rng.uniform(-1.0, 1.0, size=(max(4_000, n - count), 3))
        d2 = np.sum((trial[:, None, :] - centers[None, :, :]) ** 2, axis=2)
        keep = np.all(d2 > radii[None, :] ** 2, axis=1)
        block = trial[keep]
        accepted.append(block)
        count += len(block)
    return np.vstack(accepted)[:n]


def prescribed_u(x: np.ndarray) -> np.ndarray:
    """The boundary expression, extended to all spatial points."""
    return np.exp(np.sin(MU * x).sum(axis=1))


def prescribed_f(x: np.ndarray) -> np.ndarray:
    """Right-hand side from the problem statement."""
    phase = MU * x
    return MU**2 * prescribed_u(x) * (
        np.sin(phase) - np.cos(phase) ** 2
    ).sum(axis=1)


def model_u(x: np.ndarray, a0: float, coefficients: np.ndarray) -> np.ndarray:
    """Evaluate exp(a0 + sum_i a_i sin(mu*x_i))."""
    return np.exp(a0 + np.sin(MU * x) @ coefficients)


def model_minus_laplacian(
    x: np.ndarray, a0: float, coefficients: np.ndarray
) -> np.ndarray:
    """Analytic negative Laplacian of the fitted exponential family."""
    phase = MU * x
    u = model_u(x, a0, coefficients)
    terms = coefficients * np.sin(phase) - coefficients**2 * np.cos(phase) ** 2
    return MU**2 * u * terms.sum(axis=1)


def design_matrix(x: np.ndarray, isotropic: bool) -> np.ndarray:
    sines = np.sin(MU * x)
    if isotropic:
        return np.column_stack((np.ones(len(x)), sines.sum(axis=1)))
    return np.column_stack((np.ones(len(x)), sines))


def fit_family(
    x: np.ndarray, isotropic: bool, objective: str
) -> tuple[np.ndarray, float, float]:
    """Fit one family/objective and return parameters, cost, Jacobian condition."""
    design = design_matrix(x, isotropic)
    target = prescribed_u(x)
    log_target = np.log(target)

    def residual(theta: np.ndarray) -> np.ndarray:
        eta = design @ theta
        if objective == "level":
            return np.exp(eta) - target
        if objective == "log":
            return eta - log_target
        if objective == "relative":
            return np.exp(eta - log_target) - 1.0
        raise ValueError(f"unknown objective: {objective}")

    result = least_squares(
        residual,
        np.zeros(design.shape[1]),
        xtol=1e-14,
        ftol=1e-14,
        gtol=1e-14,
        max_nfev=2_000,
    )
    singular_values = np.linalg.svd(result.jac, compute_uv=False)
    condition = singular_values[0] / singular_values[-1]
    rms = float(np.sqrt(np.mean(residual(result.x) ** 2)))
    return result.x, rms, float(condition)


def coefficients_from_theta(theta: np.ndarray, isotropic: bool) -> tuple[float, np.ndarray]:
    if isotropic:
        return float(theta[0]), np.repeat(theta[1], 3)
    return float(theta[0]), theta[1:]


def normalized_pde_residual(
    x: np.ndarray, a0: float, coefficients: np.ndarray
) -> np.ndarray:
    residual = model_minus_laplacian(x, a0, coefficients) - prescribed_f(x)
    scale = MU**2 * prescribed_u(x) * (
        1.0 + np.abs((np.sin(MU * x) - np.cos(MU * x) ** 2).sum(axis=1))
    )
    return residual / scale


def finite_difference_pde_residual(x: np.ndarray, step: float = 2.0e-4) -> np.ndarray:
    """Independently check the PDE with a fourth-order centered Laplacian."""
    center = prescribed_u(x)
    laplacian = np.zeros(len(x))
    for axis in range(3):
        offset = np.zeros(3)
        offset[axis] = step
        laplacian += (
            -prescribed_u(x + 2.0 * offset)
            + 16.0 * prescribed_u(x + offset)
            - 30.0 * center
            + 16.0 * prescribed_u(x - offset)
            - prescribed_u(x - 2.0 * offset)
        ) / (12.0 * step**2)
    residual = -laplacian - prescribed_f(x)
    scale = MU**2 * center * (
        1.0 + np.abs((np.sin(MU * x) - np.cos(MU * x) ** 2).sum(axis=1))
    )
    return residual / scale


def boundary_clearance(
    x: np.ndarray, centers: np.ndarray, radii: np.ndarray
) -> np.ndarray:
    outer = 1.0 - np.max(np.abs(x), axis=1)
    sphere = np.min(
        np.linalg.norm(x[:, None, :] - centers[None, :, :], axis=2)
        - radii[None, :],
        axis=1,
    )
    return np.minimum(outer, sphere)


def write_csv(path: Path, rows: list[dict[str, object]]) -> None:
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def main() -> None:
    centers, radii = geometry()
    rng = np.random.default_rng(20261018)
    boundary = sample_boundary(rng, centers, radii)
    interior = sample_interior(rng, centers, radii)

    fit_rows: list[dict[str, object]] = []
    fits: dict[tuple[str, str], tuple[float, np.ndarray]] = {}
    for family, isotropic in (("isotropic", True), ("anisotropic", False)):
        for objective in ("level", "log", "relative"):
            theta, objective_rms, condition = fit_family(
                boundary, isotropic, objective
            )
            a0, coefficients = coefficients_from_theta(theta, isotropic)
            fits[(family, objective)] = (a0, coefficients)
            boundary_relative = model_u(boundary, a0, coefficients) / prescribed_u(
                boundary
            ) - 1.0
            pde_relative = normalized_pde_residual(interior, a0, coefficients)
            fit_rows.append(
                {
                    "family": family,
                    "objective": objective,
                    "a0": f"{a0:.17g}",
                    "a1": f"{coefficients[0]:.17g}",
                    "a2": f"{coefficients[1]:.17g}",
                    "a3": f"{coefficients[2]:.17g}",
                    "objective_rms": f"{objective_rms:.9e}",
                    "jacobian_condition": f"{condition:.9e}",
                    "boundary_max_relative": f"{np.max(np.abs(boundary_relative)):.9e}",
                    "pde_rms_normalized": f"{np.sqrt(np.mean(pde_relative**2)):.9e}",
                    "pde_max_normalized": f"{np.max(np.abs(pde_relative)):.9e}",
                }
            )
    write_csv(ROOT / "fit_results.csv", fit_rows)

    # Iteration 3: eliminate fitted constants using the analytic identities.
    final_a0 = 0.0
    final_coefficients = np.ones(3)
    boundary_prediction = model_u(boundary, final_a0, final_coefficients)
    boundary_target = prescribed_u(boundary)
    boundary_error = boundary_prediction - boundary_target
    pde_error = normalized_pde_residual(interior, final_a0, final_coefficients)
    fd_pde_error = finite_difference_pde_residual(interior)
    clearance = boundary_clearance(interior, centers, radii)

    summary_rows = [
        {"metric": "boundary_points", "value": str(len(boundary))},
        {"metric": "interior_points", "value": str(len(interior))},
        {
            "metric": "boundary_max_absolute_error",
            "value": f"{np.max(np.abs(boundary_error)):.17g}",
        },
        {
            "metric": "boundary_max_relative_error",
            "value": f"{np.max(np.abs(boundary_error / boundary_target)):.17g}",
        },
        {
            "metric": "pde_rms_normalized_residual",
            "value": f"{np.sqrt(np.mean(pde_error**2)):.17g}",
        },
        {
            "metric": "pde_max_normalized_residual",
            "value": f"{np.max(np.abs(pde_error)):.17g}",
        },
        {
            "metric": "finite_difference_pde_rms_normalized_residual",
            "value": f"{np.sqrt(np.mean(fd_pde_error**2)):.17g}",
        },
        {
            "metric": "finite_difference_pde_max_normalized_residual",
            "value": f"{np.max(np.abs(fd_pde_error)):.17g}",
        },
        {"metric": "minimum_sampled_clearance", "value": f"{clearance.min():.17g}"},
        {"metric": "minimum_radius", "value": f"{radii.min():.17g}"},
        {"metric": "maximum_radius", "value": f"{radii.max():.17g}"},
    ]
    write_csv(ROOT / "diagnostics_summary.csv", summary_rows)

    worst_rows: list[dict[str, object]] = []
    for idx in np.argsort(np.abs(fd_pde_error))[-20:][::-1]:
        worst_rows.append(
            {
                "kind": "interior_pde_finite_difference",
                "x1": f"{interior[idx, 0]:.17g}",
                "x2": f"{interior[idx, 1]:.17g}",
                "x3": f"{interior[idx, 2]:.17g}",
                "absolute_or_normalized_error": f"{abs(fd_pde_error[idx]):.17g}",
            }
        )
    for idx in np.argsort(np.abs(boundary_error))[-20:][::-1]:
        worst_rows.append(
            {
                "kind": "boundary_value",
                "x1": f"{boundary[idx, 0]:.17g}",
                "x2": f"{boundary[idx, 1]:.17g}",
                "x3": f"{boundary[idx, 2]:.17g}",
                "absolute_or_normalized_error": f"{abs(boundary_error[idx]):.17g}",
            }
        )
    write_csv(ROOT / "worst_cases.csv", worst_rows)

    fig, axes = plt.subplots(1, 2, figsize=(11.5, 4.8))
    axes[0].scatter(boundary_target, boundary_prediction, s=5, alpha=0.25)
    limits = [boundary_target.min(), boundary_target.max()]
    axes[0].plot(limits, limits, color="black", linewidth=1, label="identity")
    axes[0].set(xlabel="prescribed g", ylabel="ansatz u", title="Boundary parity")
    axes[0].legend(loc="upper left")
    annotation = (
        r"$u=\exp(\sum_{i=1}^3\sin(7\pi x_i))$" "\n"
        r"$a_0=0,\ (a_1,a_2,a_3)=(1,1,1)$"
    )
    axes[0].text(
        0.03,
        0.73,
        annotation,
        transform=axes[0].transAxes,
        fontsize=9,
        bbox={"facecolor": "white", "alpha": 0.85, "edgecolor": "0.7"},
    )

    display_error = np.abs(fd_pde_error)
    axes[1].scatter(clearance, display_error, s=5, alpha=0.25)
    axes[1].set_yscale("log")
    axes[1].set(
        xlabel="distance to nearest boundary",
        ylabel="normalized |PDE residual|",
        title=r"Independent 5-point check ($h=2\times10^{-4}$)",
    )
    fig.tight_layout()
    fig.savefig(ROOT / "ansatz_diagnostics.png", dpi=180)
    plt.close(fig)

    # Geometry and exactness sanity checks make failures visible in CI-style runs.
    assert np.all(clearance > 0.0)
    assert np.max(np.abs(boundary_error)) < 1e-13
    assert np.max(np.abs(pde_error)) < 1e-13


if __name__ == "__main__":
    main()
