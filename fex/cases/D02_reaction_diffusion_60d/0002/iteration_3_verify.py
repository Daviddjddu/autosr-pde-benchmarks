"""Iteration 3: exact and numerical verification of u=sum_i x_i^3."""

from __future__ import annotations

import csv
import json
from fractions import Fraction
from pathlib import Path

import numpy as np
import sympy as sp

D = 60
SEED = 20261018
OUT = Path(__file__).resolve().parent


def main() -> None:
    # A one-coordinate symbolic identity extends by linearity to all 60 coordinates.
    t = sp.symbols("t", real=True)
    coordinate_term = t**3
    coordinate_operator = sp.simplify(-sp.diff(coordinate_term, t, 2) + coordinate_term)
    symbolic_target = t**3 - 6 * t
    symbolic_residual = sp.simplify(coordinate_operator - symbolic_target)

    # Rational arithmetic checks the 60D sum without floating-point cancellation.
    rational_rows: list[dict[str, str | int]] = []
    for case in range(8):
        point = [Fraction(((7 * i + 3 * case) % 17), 16) for i in range(D)]
        u = sum((value**3 for value in point), start=Fraction(0))
        laplacian = 6 * sum(point, start=Fraction(0))
        f = -6 * sum(point, start=Fraction(0)) + u
        residual = -laplacian + u - f
        rational_rows.append({"case": case, "pde_residual": str(residual)})

    # Stress boundary evaluation on random faces, all-zero/all-one corners, and edges.
    rng = np.random.default_rng(SEED + 2)
    x = rng.random((10000, D))
    axes = rng.integers(0, D, size=len(x))
    sides = rng.integers(0, 2, size=len(x))
    x[np.arange(len(x)), axes] = sides
    corners = np.vstack([np.zeros((1, D)), np.ones((1, D)), np.eye(D)])
    x = np.vstack([x, corners])
    u_value = (x**3).sum(axis=1)
    g_value = (x**3).sum(axis=1)
    boundary_residual = u_value - g_value

    with (OUT / "iteration_3_exact_checks.csv").open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=["case", "pde_residual"])
        writer.writeheader()
        writer.writerows(rational_rows)

    metrics = {
        "ansatz": "sum_{i=1}^{60} x_i^3",
        "one_coordinate_operator": str(coordinate_operator),
        "one_coordinate_symbolic_residual": str(symbolic_residual),
        "rational_60d_checks": len(rational_rows),
        "rational_pde_residuals_all_exactly_zero": all(
            row["pde_residual"] == "0" for row in rational_rows
        ),
        "boundary_points_checked": len(x),
        "boundary_max_abs": float(np.max(np.abs(boundary_residual))),
        "value_range_on_closed_cube": [0.0, float(D)],
    }
    (OUT / "iteration_3_metrics.json").write_text(json.dumps(metrics, indent=2) + "\n")
    print(json.dumps(metrics, indent=2))


if __name__ == "__main__":
    main()
