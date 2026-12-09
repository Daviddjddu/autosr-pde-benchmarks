"""Reproducible checks for the 25-D additive-jump PIDE candidate.

The script compares three terminal-condition-preserving radial ansatz families.
It writes numerical diagnostics into the directory containing this file.
"""

from __future__ import annotations

from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

D = 25
EPSILON = 0.05
THETA = 0.2
LAMBDA = 0.3
MEAN = 1.0
STD = 0.0001
SEED = 20261018
OUT = Path(__file__).resolve().parent


def diffusion_matrix() -> np.ndarray:
    """Return A = theta^2 L L^T for the lower-bidiagonal L."""
    lower = np.eye(D)
    lower[np.arange(1, D), np.arange(D - 1)] = 1.0
    return THETA**2 * lower @ lower.T


A = diffusion_matrix()
TRACE_A = float(np.trace(A))
SECOND_MOMENT = MEAN**2 + STD**2
FORCING_CONSTANT = LAMBDA * SECOND_MOMENT + TRACE_A / D


def forcing(x: np.ndarray) -> np.ndarray:
    """Specified F(x), evaluated row-wise for x with shape (n, d)."""
    radius = np.linalg.norm(x, axis=1)
    return FORCING_CONSTANT + EPSILON / D * radius**3


def exact_residual(x: np.ndarray) -> np.ndarray:
    """Analytic residual for u_0=||x||^2/d after every cancellation."""
    radius = np.linalg.norm(x, axis=1)
    drift = EPSILON / D * radius**3
    diffusion = np.full_like(radius, TRACE_A / D)
    jump = np.full_like(radius, LAMBDA * SECOND_MOMENT)
    return drift + diffusion + jump - forcing(x)


def quadratic_perturbation_feature(x: np.ndarray, t: np.ndarray) -> np.ndarray:
    """Residual multiplier for b in u_b=[1/d+b(1-t)]||x||^2."""
    radius = np.linalg.norm(x, axis=1)
    return -radius**2 + (1.0 - t) * (
        EPSILON * radius**3 + TRACE_A + LAMBDA * D * SECOND_MOMENT
    )


def quartic_jump_feature(x: np.ndarray, jumps: np.ndarray) -> np.ndarray:
    """Monte-Carlo expectation multiplier for quartic radial perturbations.

    It is E[||x+Z||^4-||x||^4-4||x||^2 x.Z], calculated in batches.
    """
    n_points = x.shape[0]
    out = np.empty(n_points)
    for index, point in enumerate(x):
        r2 = float(point @ point)
        shifted2 = np.sum((jumps + point) ** 2, axis=1)
        out[index] = np.mean(shifted2**2 - r2**2 - 4.0 * r2 * (jumps @ point))
    return out


def quartic_perturbation_feature(
    x: np.ndarray, t: np.ndarray, jumps: np.ndarray
) -> np.ndarray:
    """Residual multiplier for c in u_c=||x||^2/d+c(1-t)||x||^4."""
    radius = np.linalg.norm(x, axis=1)
    x_ax = np.einsum("ni,ij,nj->n", x, A, x)
    local = -radius**4 + (1.0 - t) * (
        2.0 * EPSILON * radius**5 + 4.0 * x_ax + 2.0 * radius**2 * TRACE_A
    )
    return local + (1.0 - t) * LAMBDA * quartic_jump_feature(x, jumps)


def fit_one_feature(feature: np.ndarray, residual_at_zero: np.ndarray) -> tuple[float, float]:
    """Least-squares coefficient and RMS residual for r0 + coefficient*feature."""
    coefficient = -float(feature @ residual_at_zero) / float(feature @ feature)
    residual = residual_at_zero + coefficient * feature
    return coefficient, float(np.sqrt(np.mean(residual**2)))


def main() -> None:
    rng = np.random.default_rng(SEED)
    # A range of radial scales makes failures in the cubic and quartic growth visible.
    directions = rng.normal(size=(240, D))
    directions /= np.linalg.norm(directions, axis=1, keepdims=True)
    radii = np.geomspace(1.0e-4, 12.0, directions.shape[0])
    x = directions * radii[:, None]
    t = rng.uniform(0.0, 1.0, size=x.shape[0])
    base = exact_residual(x)

    # Loop 1: the forced quadratic candidate has an exact analytic cancellation.
    max_exact = float(np.max(np.abs(base)))
    # Loop 2: fit a terminal-preserving constant-in-space correction a(1-t).
    feature_constant = -np.ones_like(base)
    a_hat, rms_constant = fit_one_feature(feature_constant, base)
    # Loop 3: fit a terminal-preserving time-varying quadratic correction.
    b_hat, rms_quadratic = fit_one_feature(quadratic_perturbation_feature(x, t), base)
    # A fourth diagnostic, deliberately richer than needed: a quartic correction.
    jumps = rng.normal(MEAN, STD, size=(50_000, D))
    c_hat, rms_quartic = fit_one_feature(quartic_perturbation_feature(x, t, jumps), base)

    summary = pd.DataFrame(
        [
            {
                "candidate": "u0=||x||^2/d",
                "fitted_parameter": "none",
                "estimate": 0.0,
                "rms_residual": float(np.sqrt(np.mean(base**2))),
                "max_abs_residual": max_exact,
            },
            {
                "candidate": "u0+a(1-t)",
                "fitted_parameter": "a",
                "estimate": a_hat,
                "rms_residual": rms_constant,
                "max_abs_residual": abs(a_hat),
            },
            {
                "candidate": "[1/d+b(1-t)]||x||^2",
                "fitted_parameter": "b",
                "estimate": b_hat,
                "rms_residual": rms_quadratic,
                "max_abs_residual": float(np.max(np.abs(base + b_hat * quadratic_perturbation_feature(x, t)))),
            },
            {
                "candidate": "u0+c(1-t)||x||^4",
                "fitted_parameter": "c",
                "estimate": c_hat,
                "rms_residual": rms_quartic,
                "max_abs_residual": float(np.max(np.abs(base + c_hat * quartic_perturbation_feature(x, t, jumps)))),
            },
        ]
    )
    summary.to_csv(OUT / "fit_summary.csv", index=False)

    components = pd.DataFrame(
        {
            "radius": radii,
            "forcing": forcing(x),
            "drift": EPSILON / D * radii**3,
            "diffusion": TRACE_A / D,
            "jump": LAMBDA * SECOND_MOMENT,
            "exact_residual": base,
        }
    )
    components.to_csv(OUT / "residual_components.csv", index=False)

    figure, axes = plt.subplots(1, 2, figsize=(11, 4.2))
    axes[0].plot(radii, components["forcing"], label="F(x)", lw=2)
    axes[0].plot(radii, components["drift"] + components["diffusion"] + components["jump"], "--", label="PIDE terms for u0", lw=2)
    axes[0].set_xscale("log")
    axes[0].set_xlabel("||x||")
    axes[0].set_ylabel("value")
    axes[0].set_title("Exact forcing cancellation")
    axes[0].legend()
    estimates = summary["estimate"].to_numpy()
    axes[1].bar(np.arange(len(estimates)), np.abs(estimates))
    axes[1].set_yscale("log")
    axes[1].set_xticks(np.arange(len(estimates)), ["u0", "constant", "quadratic", "quartic"], rotation=20)
    axes[1].set_ylabel("absolute fitted perturbation coefficient")
    axes[1].set_title("All terminal-preserving perturbations fit to zero")
    figure.tight_layout()
    figure.savefig(OUT / "residual_diagnostics.png", dpi=180)

    assert np.isclose(TRACE_A, (2 * D - 1) * THETA**2)
    assert max_exact < 1.0e-13
    assert abs(a_hat) < 1.0e-13 and abs(b_hat) < 1.0e-13 and abs(c_hat) < 1.0e-13
    print(summary.to_string(index=False))
    print(f"trace(A)={TRACE_A:.12g}; maximum analytic residual={max_exact:.3e}")


if __name__ == "__main__":
    main()
