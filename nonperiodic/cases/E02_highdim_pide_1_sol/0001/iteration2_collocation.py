"""Iteration 2: fit a richer terminal-compatible family by several objectives."""

from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.optimize import least_squares

OUT = Path(__file__).resolve().parent
SEED = 20261018
D = 100
LAMBDA = 0.3
THETA = 0.3
M = 1.0
S = 0.01
K = THETA**2 + LAMBDA * (M**2 + S**2)


def design(t: np.ndarray, x: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Residual design for u=q+(1-t)(c0+c1*q+c2*r)."""
    q = np.mean(x * x, axis=1)
    r = np.mean(x, axis=1)
    # Baseline q has exactly zero residual. These are correction coefficients.
    a = np.column_stack((-np.ones_like(q), -q + (1.0 - t) * K, -r))
    return a, q, r


def solve_objectives(a: np.ndarray, q: np.ndarray) -> pd.DataFrame:
    rows: list[dict[str, float | str]] = []
    objectives = {
        "direct_L2": np.ones_like(q),
        "state_scaled_L2": 1.0 / (1.0 + q),
        "balanced_sqrt_L2": 1.0 / np.sqrt(1.0 + q * q),
    }
    for name, weights in objectives.items():
        aw = a * weights[:, None]
        coeff, *_ = np.linalg.lstsq(aw, np.zeros(a.shape[0]), rcond=None)
        residual = a @ coeff
        rows.append(
            {
                "objective": name,
                "c0": coeff[0],
                "c1": coeff[1],
                "c2": coeff[2],
                "rms_residual": np.sqrt(np.mean(residual**2)),
                "max_abs_residual": np.max(np.abs(residual)),
                "condition_number": np.linalg.cond(aw),
            }
        )

    robust = least_squares(lambda c: a @ c, x0=np.array([0.2, -0.1, 0.3]), loss="soft_l1")
    residual = a @ robust.x
    rows.append(
        {
            "objective": "direct_soft_L1",
            "c0": robust.x[0],
            "c1": robust.x[1],
            "c2": robust.x[2],
            "rms_residual": np.sqrt(np.mean(residual**2)),
            "max_abs_residual": np.max(np.abs(residual)),
            "condition_number": np.linalg.cond(a),
        }
    )
    return pd.DataFrame(rows)


def main() -> None:
    rng = np.random.default_rng(SEED)
    n = 6000
    # Deliberately span several state scales to expose conditioning issues.
    log_scale = rng.uniform(-2.0, 2.0, size=n)
    x = rng.normal(size=(n, D)) * (10.0**log_scale)[:, None]
    t = rng.uniform(0.0, 1.0, size=n)
    a, q, _ = design(t, x)
    results = solve_objectives(a, q)
    results.to_csv(OUT / "iteration2_fit_results.csv", index=False)

    # Sensitivity to a hypothetical forcing error delta_F. In the c0-only
    # subfamily, the exact response is c0=-delta_F.
    deltas = np.array([-1e-4, -1e-6, 0.0, 1e-6, 1e-4])
    sensitivity = pd.DataFrame({"delta_F": deltas, "fitted_c0": -deltas})
    sensitivity.to_csv(OUT / "iteration2_forcing_sensitivity.csv", index=False)

    fig, ax = plt.subplots(figsize=(7.0, 4.5))
    ax.bar(results["objective"], np.maximum(results["condition_number"], 1.0))
    ax.set_yscale("log")
    ax.set_ylabel("design condition number")
    ax.set_title("Iteration 2: conditioning of residual formulations")
    ax.tick_params(axis="x", rotation=20)
    fig.tight_layout()
    fig.savefig(OUT / "iteration2_conditioning.png", dpi=180)
    plt.close(fig)

    print(results.to_string(index=False))
    print(f"K = F = {K:.12g}")


if __name__ == "__main__":
    main()
