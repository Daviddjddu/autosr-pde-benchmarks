"""Iteration 1: fit a broad positive feature-based ansatz by collocation."""

from __future__ import annotations

import csv
from pathlib import Path

import numpy as np
from scipy.optimize import least_squares

D = 55
SEED = 20261018
OUT = Path(__file__).resolve().parent


def features(x: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    c = np.cos(x).mean(axis=1)
    q = np.square(np.sin(x)).sum(axis=1) / D**2
    return c, q


def forcing(c: np.ndarray, q: np.ndarray) -> np.ndarray:
    return (c - q + 1.0) * np.exp(c) + np.exp(2.0 * c)


def residuals(
    theta: np.ndarray,
    c_int: np.ndarray,
    q_int: np.ndarray,
    c_bnd: np.ndarray,
) -> np.ndarray:
    """Residual for u=A exp(beta*C)+b, parameterizing A=exp(log_A)>0."""
    log_a, beta, b = theta
    a = np.exp(log_a)
    e = np.exp(beta * c_int)
    u = a * e + b
    # Delta exp(beta*C) = exp(beta*C) * (-beta*C + beta**2*Q).
    pde = a * e * (beta * c_int - beta**2 * q_int) + u + u**2
    r_pde = pde - forcing(c_int, q_int)
    r_bnd = a * np.exp(beta * c_bnd) + b - np.exp(c_bnd)
    # Equal aggregate influence for interior and boundary blocks.
    return np.concatenate(
        [r_pde / np.sqrt(c_int.size), r_bnd / np.sqrt(c_bnd.size)]
    )


def main() -> None:
    rng = np.random.default_rng(SEED)
    x_int = rng.uniform(-1.0, 1.0, size=(5000, D))
    x_bnd = rng.uniform(-1.0, 1.0, size=(2500, D))
    fixed_coordinate = rng.integers(0, D, size=x_bnd.shape[0])
    x_bnd[np.arange(x_bnd.shape[0]), fixed_coordinate] = rng.choice(
        [-1.0, 1.0], size=x_bnd.shape[0]
    )
    c_int, q_int = features(x_int)
    c_bnd, _ = features(x_bnd)

    starts = [
        (-1.0, 0.25, 0.5),
        (0.0, 1.0, 0.0),
        (0.7, 1.8, -0.5),
        (-2.0, 3.0, 1.0),
        (1.0, -0.5, -1.0),
    ]
    rows: list[dict[str, float | int | bool]] = []
    for index, start in enumerate(starts):
        fit = least_squares(
            residuals,
            x0=np.asarray(start),
            args=(c_int, q_int, c_bnd),
            xtol=1e-14,
            ftol=1e-14,
            gtol=1e-14,
            max_nfev=5000,
        )
        raw = residuals(fit.x, c_int, q_int, c_bnd)
        rows.append(
            {
                "start_id": index,
                "success": fit.success,
                "nfev": fit.nfev,
                "A": float(np.exp(fit.x[0])),
                "beta": float(fit.x[1]),
                "b": float(fit.x[2]),
                "scaled_residual_rmse": float(np.sqrt(np.mean(raw**2))),
                "cost": float(fit.cost),
            }
        )

    output = OUT / "iteration1_multistart.csv"
    with output.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=rows[0].keys())
        writer.writeheader()
        writer.writerows(rows)

    print(f"wrote {output}")
    for row in rows:
        print(row)


if __name__ == "__main__":
    main()
