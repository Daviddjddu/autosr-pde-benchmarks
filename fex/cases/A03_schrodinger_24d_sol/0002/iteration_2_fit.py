"""Iteration 2: independently fit the generalized exponential family.

Fits A and beta with several residual formulations, using a fixed random sample.
This is a numerical cross-check, not needed for the exact proof.
"""

import csv
import json
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from scipy.optimize import least_squares

OUT = Path(__file__).resolve().parent
D = 24
SEED = 240218
N_TRAIN = 12_000
N_TEST = 30_000


def invariants(x: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    c = np.cos(x).mean(axis=1)
    q = np.square(np.sin(x)).sum(axis=1) / D**2
    return c, q


def reduced_residual(
    log_a: float, beta: float, c: np.ndarray, q: np.ndarray
) -> np.ndarray:
    """Return R/u; this avoids exponential amplitude weighting by u."""
    a2 = np.exp(2 * log_a)
    return (
        (beta - 1) * c
        + (1 - beta**2) * q
        + a2 * np.exp(2 * beta * c)
        - np.exp(2 * c) / 9
    )


def absolute_residual(
    log_a: float, beta: float, c: np.ndarray, q: np.ndarray
) -> np.ndarray:
    a = np.exp(log_a)
    return a * np.exp(beta * c) * reduced_residual(log_a, beta, c, q)


def main() -> None:
    rng = np.random.default_rng(SEED)
    train = rng.uniform(-1, 1, size=(N_TRAIN, D))
    test = rng.uniform(-1, 1, size=(N_TEST, D))
    c_train, q_train = invariants(train)
    c_test, q_test = invariants(test)

    formulations = {
        "reduced_linear": (
            lambda p: reduced_residual(p[0], p[1], c_train, q_train),
            "linear",
        ),
        "absolute_linear": (
            lambda p: absolute_residual(p[0], p[1], c_train, q_train),
            "linear",
        ),
        "reduced_soft_l1": (
            lambda p: reduced_residual(p[0], p[1], c_train, q_train),
            "soft_l1",
        ),
    }
    starts = [(-2.0, 0.3), (-0.2, 1.8), (0.5, -0.5)]
    rows: list[dict[str, float | str | int]] = []
    for name, (fun, loss) in formulations.items():
        for start_id, start in enumerate(starts):
            result = least_squares(fun, x0=start, loss=loss, max_nfev=3000)
            log_a, beta = result.x
            test_r = reduced_residual(log_a, beta, c_test, q_test)
            rows.append(
                {
                    "formulation": name,
                    "start_id": start_id,
                    "A": float(np.exp(log_a)),
                    "beta": float(beta),
                    "test_rmse_R_over_u": float(np.sqrt(np.mean(test_r**2))),
                    "test_max_abs_R_over_u": float(np.max(np.abs(test_r))),
                    "nfev": int(result.nfev),
                }
            )

    with (OUT / "iteration_2_fit_results.csv").open(
        "w", newline="", encoding="utf-8"
    ) as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)

    # Objective landscape near the exact solution illustrates identifiability.
    a_grid = np.linspace(0.28, 0.39, 121)
    beta_grid = np.linspace(0.75, 1.25, 121)
    landscape = np.empty((beta_grid.size, a_grid.size))
    for i, beta in enumerate(beta_grid):
        for j, a in enumerate(a_grid):
            r = reduced_residual(np.log(a), beta, c_train, q_train)
            landscape[i, j] = np.sqrt(np.mean(r**2))

    fig, ax = plt.subplots(figsize=(7.2, 5.4))
    levels = np.geomspace(max(landscape.min(), 1e-10), landscape.max(), 18)
    contour = ax.contourf(a_grid, beta_grid, landscape, levels=levels, norm="log")
    ax.plot([1 / 3], [1], "r*", ms=13, label=r"exact: $A=1/3,\ \beta=1$")
    ax.set(xlabel="A", ylabel=r"$\beta$", title=r"RMSE of $R/u$ for $u=Ae^{\beta C}$")
    ax.legend()
    fig.colorbar(contour, ax=ax, label="RMSE")
    fig.tight_layout()
    fig.savefig(OUT / "iteration_2_objective_landscape.png", dpi=180)
    plt.close(fig)

    summary = {
        "seed": SEED,
        "n_train": N_TRAIN,
        "n_test": N_TEST,
        "exact_A": 1 / 3,
        "exact_beta": 1.0,
        "fits": rows,
    }
    (OUT / "iteration_2_summary.json").write_text(
        json.dumps(summary, indent=2), encoding="utf-8"
    )
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
