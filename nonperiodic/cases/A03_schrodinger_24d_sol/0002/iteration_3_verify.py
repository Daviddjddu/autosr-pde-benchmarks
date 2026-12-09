"""Iteration 3: verify the exact PDE and integral constraint independently."""

import json
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from scipy.integrate import quad

OUT = Path(__file__).resolve().parent
D = 24
SEED = 20261018
N = 100_000


def main() -> None:
    # Tensor-product factorization turns the 24D mean into one 1D quadrature.
    one_dim, quad_error = quad(lambda s: np.exp(np.cos(s) / D), -1, 1, epsabs=1e-14)
    target_m = (one_dim / 2) ** D / 3

    rng = np.random.default_rng(SEED)
    x = rng.uniform(-1, 1, size=(N, D))
    c = np.cos(x).mean(axis=1)
    q = np.square(np.sin(x)).sum(axis=1) / D**2
    u = np.exp(c) / 3

    # Analytic derivatives evaluated numerically at random points.
    laplacian_u = u * (-c + q)
    potential = -np.exp(2 * c) / 9 + q - c
    residual = -laplacian_u + u**3 + potential * u

    mc_mean = float(u.mean())
    mc_se = float(u.std(ddof=1) / np.sqrt(N))
    negative_mean = -target_m

    metrics = {
        "dimension": D,
        "seed": SEED,
        "sample_size": N,
        "one_dim_integral": one_dim,
        "quadrature_error_estimate": quad_error,
        "target_m": target_m,
        "positive_solution_factorized_mean": target_m,
        "negative_branch_mean": negative_mean,
        "monte_carlo_mean": mc_mean,
        "monte_carlo_standard_error": mc_se,
        "mean_z_score": (mc_mean - target_m) / mc_se,
        "pde_residual_rmse": float(np.sqrt(np.mean(residual**2))),
        "pde_residual_max_abs": float(np.max(np.abs(residual))),
        "u_min_sample": float(u.min()),
        "u_max_sample": float(u.max()),
        "theoretical_u_range_on_closed_cube": [
            float(np.exp(np.cos(1)) / 3),
            float(np.e / 3),
        ],
    }
    (OUT / "iteration_3_verification.json").write_text(
        json.dumps(metrics, indent=2), encoding="utf-8"
    )

    fig, axes = plt.subplots(1, 2, figsize=(10.5, 4.2))
    axes[0].hist(residual, bins=80, color="#3b82f6")
    axes[0].set(
        xlabel="PDE residual R",
        ylabel="count",
        title=r"$u=e^C/3$: floating-point residual",
    )
    axes[1].scatter(c[::50], residual[::50], s=5, alpha=0.35)
    axes[1].axhline(0, color="black", lw=1)
    axes[1].set(xlabel="C(x)", ylabel="PDE residual R", title="Residual versus C")
    fig.suptitle(r"Exact ansatz $u(x)=\frac{1}{3}\exp(\frac{1}{24}\sum_i\cos x_i)$")
    fig.tight_layout()
    fig.savefig(OUT / "iteration_3_residual_diagnostics.png", dpi=180)
    plt.close(fig)
    print(json.dumps(metrics, indent=2))


if __name__ == "__main__":
    main()
