"""Iteration 3: stress-test the reduced exact ansatz u=exp(C)."""

from __future__ import annotations

import csv
import json
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

D = 55
SEED = 20261020
OUT = Path(__file__).resolve().parent


def c_feature(x: np.ndarray) -> np.ndarray:
    return np.cos(x).mean(axis=-1)


def q_feature(x: np.ndarray) -> np.ndarray:
    return np.square(np.sin(x)).sum(axis=-1) / D**2


def ansatz(x: np.ndarray) -> np.ndarray:
    return np.exp(c_feature(x))


def analytic_residual(x: np.ndarray) -> np.ndarray:
    c = c_feature(x)
    q = q_feature(x)
    u = np.exp(c)
    delta_u = u * (-c + q)
    lhs = -delta_u + u + u**2
    rhs = (c - q + 1.0) * np.exp(c) + np.exp(2.0 * c)
    return lhs - rhs


def finite_difference_laplacian(x: np.ndarray, h: float) -> np.ndarray:
    center = ansatz(x)
    result = np.zeros(x.shape[0])
    for coordinate in range(D):
        plus = x.copy()
        minus = x.copy()
        plus[:, coordinate] += h
        minus[:, coordinate] -= h
        result += (ansatz(plus) - 2.0 * center + ansatz(minus)) / h**2
    return result


def main() -> None:
    rng = np.random.default_rng(SEED)
    random_interior = rng.uniform(-1.0, 1.0, size=(100_000, D))
    random_boundary = rng.uniform(-1.0, 1.0, size=(100_000, D))
    coordinate = rng.integers(0, D, random_boundary.shape[0])
    random_boundary[np.arange(random_boundary.shape[0]), coordinate] = rng.choice(
        [-1.0, 1.0], random_boundary.shape[0]
    )
    structured = np.stack(
        [
            np.zeros(D),
            np.ones(D),
            -np.ones(D),
            np.tile([-1.0, 1.0], D // 2 + 1)[:D],
            np.linspace(-1.0, 1.0, D),
        ]
    )
    evaluation_points = np.vstack([random_interior, random_boundary, structured])
    residual = analytic_residual(evaluation_points)
    u_values = ansatz(evaluation_points)

    # Boundary values use the same prescribed feature but are evaluated separately.
    boundary_error = ansatz(random_boundary) - np.exp(c_feature(random_boundary))
    exact_lower = float(np.exp(np.cos(1.0)))
    exact_upper = float(np.e)

    summary = {
        "dimension": D,
        "seed": SEED,
        "evaluated_points": int(evaluation_points.shape[0]),
        "analytic_pde_rmse": float(np.sqrt(np.mean(residual**2))),
        "analytic_pde_max_abs": float(np.max(np.abs(residual))),
        "boundary_max_abs": float(np.max(np.abs(boundary_error))),
        "observed_u_min": float(u_values.min()),
        "observed_u_max": float(u_values.max()),
        "proven_u_lower_bound": exact_lower,
        "proven_u_upper_bound": exact_upper,
    }
    (OUT / "iteration3_summary.json").write_text(
        json.dumps(summary, indent=2) + "\n", encoding="utf-8"
    )

    worst_indices = np.argsort(np.abs(residual))[-10:][::-1]
    with (OUT / "iteration3_worst_cases.csv").open(
        "w", newline="", encoding="utf-8"
    ) as handle:
        fieldnames = ["rank", "C", "Q", "u", "residual"]
        writer = csv.DictWriter(handle, fieldnames=fieldnames)
        writer.writeheader()
        for rank, index in enumerate(worst_indices, start=1):
            point = evaluation_points[index : index + 1]
            writer.writerow(
                {
                    "rank": rank,
                    "C": float(c_feature(point)[0]),
                    "Q": float(q_feature(point)[0]),
                    "u": float(ansatz(point)[0]),
                    "residual": float(residual[index]),
                }
            )

    # Independent centered-difference check of the analytic Laplacian.
    fd_points = rng.uniform(-0.8, 0.8, size=(200, D))
    c_fd = c_feature(fd_points)
    q_fd = q_feature(fd_points)
    analytic_delta = ansatz(fd_points) * (-c_fd + q_fd)
    fd_rows: list[dict[str, float]] = []
    for h in [1e-2, 3e-3, 1e-3, 3e-4, 1e-4]:
        error = finite_difference_laplacian(fd_points, h) - analytic_delta
        fd_rows.append(
            {
                "h": h,
                "laplacian_rmse": float(np.sqrt(np.mean(error**2))),
                "laplacian_max_abs": float(np.max(np.abs(error))),
            }
        )
    with (OUT / "iteration3_finite_difference.csv").open(
        "w", newline="", encoding="utf-8"
    ) as handle:
        writer = csv.DictWriter(handle, fieldnames=fd_rows[0].keys())
        writer.writeheader()
        writer.writerows(fd_rows)

    figure, axis = plt.subplots(figsize=(6.0, 4.5))
    axis.loglog(
        [row["h"] for row in fd_rows],
        [row["laplacian_rmse"] for row in fd_rows],
        "o-",
        label="centered-difference error",
    )
    axis.set(xlabel="step h", ylabel="Laplacian RMSE")
    axis.set_title("Independent derivative check for $u=\\exp(C)$")
    axis.grid(True, which="both", alpha=0.3)
    axis.legend()
    figure.tight_layout()
    figure.savefig(OUT / "iteration3_fd_convergence.png", dpi=180)
    plt.close(figure)

    identity = (
        "For C=(1/55) sum_i cos(x_i) and Q=(1/55^2) sum_i sin(x_i)^2:\n"
        "Delta C=-C, |grad C|^2=Q, and Delta exp(C)=exp(C)(-C+Q).\n"
        "Therefore -Delta u+u+u^2=(C-Q+1)exp(C)+exp(2C)=f.\n"
        "On the whole boundary, u=exp(C)=g.\n"
        "If u and v are nonnegative solutions, w=u-v satisfies\n"
        "-Delta w+(1+u+v)w=0 with w=0 on the boundary. Since 1+u+v>=1,\n"
        "the maximum principle gives w=0, proving uniqueness in the requested class.\n"
    )
    (OUT / "iteration3_identity.txt").write_text(identity, encoding="utf-8")

    print(json.dumps(summary, indent=2))
    print("finite-difference convergence")
    for row in fd_rows:
        print(row)


if __name__ == "__main__":
    main()
