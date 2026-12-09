"""Compare three committor ansatz iterations and validate the exact candidate."""

from __future__ import annotations

import csv
from dataclasses import dataclass
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from scipy.integrate import quad, solve_bvp
from scipy.optimize import least_squares

T = 0.2
BETA = 1.0 / T
OUTDIR = Path(__file__).resolve().parent


def u(x: np.ndarray | float) -> np.ndarray | float:
    """One-dimensional double-well potential."""
    return (np.asarray(x) ** 2 - 1.0) ** 2


def du(x: np.ndarray | float) -> np.ndarray | float:
    """Derivative of the one-dimensional potential."""
    return 4.0 * np.asarray(x) * (np.asarray(x) ** 2 - 1.0)


Z, Z_ERR = quad(
    lambda s: np.exp(BETA * u(s)),
    -1.0,
    1.0,
    epsabs=1e-13,
    epsrel=1e-13,
)


def q_exact(x: np.ndarray) -> np.ndarray:
    """Exact integrating-factor committor evaluated by adaptive quadrature."""
    flat = np.asarray(x, dtype=float).ravel()
    values = np.array(
        [
            quad(
                lambda s: np.exp(BETA * u(s)),
                -1.0,
                xi,
                epsabs=2e-13,
                epsrel=2e-13,
            )[0]
            / Z
            for xi in flat
        ]
    )
    return values.reshape(np.asarray(x).shape)


def exact_derivatives(x: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    q1 = np.exp(BETA * u(x)) / Z
    q2 = BETA * du(x) * q1
    return q1, q2


def q_linear(x: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    return 0.5 * (x + 1.0), np.full_like(x, 0.5), np.zeros_like(x)


def q_polynomial(x: np.ndarray, bc: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Odd quintic about 1/2, with endpoint values imposed exactly."""
    b, c = bc
    a = 0.5 - b - c
    q = 0.5 + a * x + b * x**3 + c * x**5
    q1 = a + 3.0 * b * x**2 + 5.0 * c * x**4
    q2 = 6.0 * b * x + 20.0 * c * x**3
    return q, q1, q2


def pde_residual(x: np.ndarray, q1: np.ndarray, q2: np.ndarray) -> np.ndarray:
    return T * q2 - du(x) * q1


def fit_polynomials(x_fit: np.ndarray) -> dict[str, np.ndarray]:
    """Fit the same polynomial by three numerically distinct objectives."""
    q_ref = q_exact(x_fit)

    value_fit = least_squares(
        lambda bc: q_polynomial(x_fit, bc)[0] - q_ref,
        x0=np.zeros(2),
        loss="linear",
        xtol=1e-14,
        ftol=1e-14,
        gtol=1e-14,
    ).x
    residual_fit = least_squares(
        lambda bc: pde_residual(x_fit, *q_polynomial(x_fit, bc)[1:]),
        x0=np.zeros(2),
        loss="linear",
        xtol=1e-14,
        ftol=1e-14,
        gtol=1e-14,
    ).x
    robust_fit = least_squares(
        lambda bc: pde_residual(x_fit, *q_polynomial(x_fit, bc)[1:]),
        x0=np.zeros(2),
        loss="soft_l1",
        f_scale=0.02,
        xtol=1e-14,
        ftol=1e-14,
        gtol=1e-14,
        max_nfev=10000,
    ).x
    return {"value_L2": value_fit, "PDE_L2": residual_fit, "PDE_robust": robust_fit}


def solve_numerical_reference(x: np.ndarray) -> np.ndarray:
    """Independent numerical BVP reference, without using the integral formula."""

    def fun(x_bvp: np.ndarray, y: np.ndarray) -> np.ndarray:
        return np.vstack((y[1], du(x_bvp) * y[1] / T))

    def bc(ya: np.ndarray, yb: np.ndarray) -> np.ndarray:
        return np.array([ya[0], yb[0] - 1.0])

    mesh = np.linspace(-1.0, 1.0, 101)
    guess = np.vstack(((mesh + 1.0) / 2.0, np.full_like(mesh, 0.5)))
    solution = solve_bvp(fun, bc, mesh, guess, tol=1e-10, max_nodes=20000)
    if not solution.success:
        raise RuntimeError(solution.message)
    return solution.sol(x)[0]


@dataclass
class Metrics:
    name: str
    max_value_error: float
    rms_value_error: float
    max_pde_residual: float
    rms_pde_residual: float
    q_min: float
    q_max: float
    min_derivative: float
    endpoint_error: float


def compute_metrics(
    name: str,
    x: np.ndarray,
    q: np.ndarray,
    q1: np.ndarray,
    q2: np.ndarray,
    q_ref: np.ndarray,
) -> Metrics:
    residual = pde_residual(x, q1, q2)
    error = q - q_ref
    return Metrics(
        name=name,
        max_value_error=float(np.max(np.abs(error))),
        rms_value_error=float(np.sqrt(np.mean(error**2))),
        max_pde_residual=float(np.max(np.abs(residual))),
        rms_pde_residual=float(np.sqrt(np.mean(residual**2))),
        q_min=float(np.min(q)),
        q_max=float(np.max(q)),
        min_derivative=float(np.min(q1)),
        endpoint_error=float(max(abs(q[0]), abs(q[-1] - 1.0))),
    )


def main() -> None:
    x_fit = np.linspace(-1.0, 1.0, 1001)
    x = np.linspace(-1.0, 1.0, 4001)
    q_ref = q_exact(x)
    polynomial_fits = fit_polynomials(x_fit)

    candidates: dict[str, tuple[np.ndarray, np.ndarray, np.ndarray]] = {
        "iteration_1_linear": q_linear(x)
    }
    for objective, coeffs in polynomial_fits.items():
        candidates[f"iteration_2_quintic_{objective}"] = q_polynomial(x, coeffs)
    exact_q1, exact_q2 = exact_derivatives(x)
    candidates["iteration_3_integrating_factor"] = (q_ref, exact_q1, exact_q2)

    metrics = [compute_metrics(name, x, *values, q_ref) for name, values in candidates.items()]
    with (OUTDIR / "candidate_metrics.csv").open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(Metrics.__annotations__))
        writer.writeheader()
        writer.writerows(vars(row) for row in metrics)

    with (OUTDIR / "polynomial_fits.csv").open("w", newline="") as handle:
        writer = csv.writer(handle)
        writer.writerow(["objective", "a", "b", "c"])
        for objective, coeffs in polynomial_fits.items():
            b, c = coeffs
            writer.writerow([objective, 0.5 - b - c, b, c])

    sample_x = np.array([-1.0, -0.75, -0.5, -0.25, 0.0, 0.25, 0.5, 0.75, 1.0])
    with (OUTDIR / "exact_samples.csv").open("w", newline="") as handle:
        writer = csv.writer(handle)
        writer.writerow(["x1", "q_exact"])
        writer.writerows(zip(sample_x, q_exact(sample_x), strict=True))

    # Independent BVP check and direct checks of the defining constraints.
    q_bvp = solve_numerical_reference(x)
    bvp_error = float(np.max(np.abs(q_ref - q_bvp)))
    exact_residual = pde_residual(x, exact_q1, exact_q2)
    symmetry_error = float(np.max(np.abs(q_ref + q_exact(-x) - 1.0)))
    validation_lines = [
        f"normalization_Z={Z:.16g}",
        f"quadrature_Z_error_estimate={Z_ERR:.3e}",
        f"max_integral_vs_independent_BVP_error={bvp_error:.3e}",
        f"max_analytic_PDE_residual={np.max(np.abs(exact_residual)):.3e}",
        f"max_symmetry_error={symmetry_error:.3e}",
        f"endpoint_values={q_ref[0]:.16g},{q_ref[-1]:.16g}",
        f"range_on_grid={np.min(q_ref):.16g},{np.max(q_ref):.16g}",
        f"minimum_derivative={np.min(exact_q1):.16g}",
        "transverse_first_derivatives=0 (by construction)",
        "transverse_second_derivatives=0 (by construction)",
    ]
    (OUTDIR / "validation.txt").write_text("\n".join(validation_lines) + "\n")

    best_poly_name = min(
        (name for name in candidates if "quintic" in name),
        key=lambda name: np.max(np.abs(candidates[name][0] - q_ref)),
    )
    fig, axes = plt.subplots(2, 1, figsize=(7.2, 8.0), constrained_layout=True)
    axes[0].plot(x, q_ref, color="black", linewidth=2.5, label="integrating factor (exact)")
    axes[0].plot(x, candidates["iteration_1_linear"][0], "--", label="linear")
    axes[0].plot(x, candidates[best_poly_name][0], ":", linewidth=2.5, label=best_poly_name)
    axes[0].set(xlabel=r"$x_1$", ylabel=r"$q(x_1)$", title="Three ansatz iterations")
    axes[0].legend(fontsize=8)
    axes[0].grid(alpha=0.25)

    for name in ["iteration_1_linear", best_poly_name, "iteration_3_integrating_factor"]:
        _, q1, q2 = candidates[name]
        axes[1].plot(x, pde_residual(x, q1, q2), label=name)
    axes[1].set(
        xlabel=r"$x_1$",
        ylabel=r"$Tq''-U'q'$",
        title="Pointwise PDE residual (analytic derivatives)",
    )
    axes[1].legend(fontsize=8)
    axes[1].grid(alpha=0.25)
    fig.savefig(OUTDIR / "ansatz_diagnostics.png", dpi=180)
    plt.close(fig)

    assert bvp_error < 2e-9
    assert np.max(np.abs(exact_residual)) < 1e-12
    assert np.min(exact_q1) > 0.0
    assert np.min(q_ref) >= 0.0 and np.max(q_ref) <= 1.0
    print("\n".join(validation_lines))


if __name__ == "__main__":
    main()
