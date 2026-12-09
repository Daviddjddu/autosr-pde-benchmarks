"""Iteration 1: recover a symmetric degree-three polynomial from the PDE.

The candidate space is span{1, sum(x_i), sum(x_i^2), sum(x_i^3)}.
All calculations use nu=mu=1 and d=60.
"""

from __future__ import annotations

import json
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

D = 60
SEED = 20261018
OUT = Path(__file__).resolve().parent


def features(x: np.ndarray) -> np.ndarray:
    """Return candidate solution basis values."""
    return np.column_stack(
        [np.ones(len(x)), x.sum(axis=1), (x**2).sum(axis=1), (x**3).sum(axis=1)]
    )


def operator_features(x: np.ndarray) -> np.ndarray:
    """Return (-Delta+1) applied to every solution basis function."""
    s1 = x.sum(axis=1)
    s2 = (x**2).sum(axis=1)
    s3 = (x**3).sum(axis=1)
    return np.column_stack([np.ones(len(x)), s1, s2 - 2 * D, s3 - 6 * s1])


def forcing(x: np.ndarray) -> np.ndarray:
    return (x**3).sum(axis=1) - 6 * x.sum(axis=1)


def main() -> None:
    rng = np.random.default_rng(SEED)
    x_train = rng.random((800, D))
    design = operator_features(x_train)
    coeff, _, rank, singular = np.linalg.lstsq(design, forcing(x_train), rcond=None)

    x_test = rng.random((4096, D))
    pde_residual = operator_features(x_test) @ coeff - forcing(x_test)

    # Boundary values are an out-of-objective test in this first iteration.
    x_face = rng.random((4096, D))
    face_axis = rng.integers(0, D, size=len(x_face))
    face_side = rng.integers(0, 2, size=len(x_face))
    x_face[np.arange(len(x_face)), face_axis] = face_side
    boundary_residual = features(x_face) @ coeff - (x_face**3).sum(axis=1)

    metrics = {
        "candidate": "a0 + a1*S1 + a2*S2 + a3*S3",
        "coefficients_a0_a1_a2_a3": coeff.tolist(),
        "design_rank": int(rank),
        "design_condition_number": float(singular[0] / singular[-1]),
        "test_pde_residual_max_abs": float(np.max(np.abs(pde_residual))),
        "test_pde_residual_rms": float(np.sqrt(np.mean(pde_residual**2))),
        "boundary_residual_max_abs": float(np.max(np.abs(boundary_residual))),
        "boundary_residual_rms": float(np.sqrt(np.mean(boundary_residual**2))),
    }
    (OUT / "iteration_1_metrics.json").write_text(json.dumps(metrics, indent=2) + "\n")

    fig, ax = plt.subplots(figsize=(6.2, 4.0))
    ax.scatter(x_test.sum(axis=1), pde_residual, s=7, alpha=0.35)
    ax.axhline(0.0, color="black", linewidth=0.8)
    ax.set_xlabel(r"$S_1=\sum_i x_i$")
    ax.set_ylabel(r"PDE residual $(-\Delta+1)u-f$")
    ax.set_title("Iteration 1: held-out interior residual")
    fig.tight_layout()
    fig.savefig(OUT / "iteration_1_residual.png", dpi=180)
    plt.close(fig)

    print(json.dumps(metrics, indent=2))


if __name__ == "__main__":
    main()
