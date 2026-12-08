"""Iteration 3: exact symbolic verification and perturbation sensitivity checks."""

from __future__ import annotations

import json
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import sympy as sp

DIMENSION = 20
OUTPUT_DIR = Path(__file__).resolve().parent


def main() -> None:
    coordinates = sp.symbols(f"x0:{DIMENSION}", real=True)
    solution = sp.Rational(1, 2) * sum(value**2 for value in coordinates)
    boundary_data = sp.Rational(1, 2) * sum(value**2 for value in coordinates)
    laplacian = sp.simplify(
        sum(sp.diff(solution, value, 2) for value in coordinates)
    )
    pde_residual = sp.simplify(-laplacian + DIMENSION)

    # The trace expression is the same polynomial as g. Check every face and sign.
    boundary_residuals = [
        sp.simplify(
            solution.subs(coordinates[axis], sign)
            - boundary_data.subs(coordinates[axis], sign)
        )
        for axis in range(DIMENSION)
        for sign in (-1, 1)
    ]

    # Three instructive perturbations show why both constraints are required.
    epsilon = sp.symbols("epsilon", real=True)
    constant_shift = solution + epsilon
    harmonic_anisotropy = solution + epsilon * (
        coordinates[0] ** 2 - coordinates[1] ** 2
    )
    bubble = sp.prod(1 - value**2 for value in coordinates)
    boundary_preserving = solution + epsilon * bubble
    perturbation_pde_residuals = {
        "constant_shift": sp.simplify(
            -sum(sp.diff(constant_shift, value, 2) for value in coordinates)
            + DIMENSION
        ),
        "harmonic_anisotropy": sp.simplify(
            -sum(sp.diff(harmonic_anisotropy, value, 2) for value in coordinates)
            + DIMENSION
        ),
        "boundary_preserving_bubble_at_origin": sp.simplify(
            (
                -sum(
                    sp.diff(boundary_preserving, value, 2)
                    for value in coordinates
                )
                + DIMENSION
            ).subs({value: 0 for value in coordinates})
        ),
    }

    metrics = {
        "iteration": 3,
        "candidate": "u(x) = (1/2) sum_i x_i^2",
        "free_parameter_count": 0,
        "symbolic_laplacian": str(laplacian),
        "symbolic_pde_residual": str(pde_residual),
        "faces_checked": len(boundary_residuals),
        "all_symbolic_boundary_residuals_zero": all(
            residual == 0 for residual in boundary_residuals
        ),
        "uniqueness_argument": (
            "For w=u-g, -Delta w=0 and w=0 on the boundary; "
            "the maximum principle gives w=0."
        ),
        "perturbation_pde_residuals": {
            key: str(value) for key, value in perturbation_pde_residuals.items()
        },
        "perturbation_boundary_failures": {
            "constant_shift": "epsilon on every face",
            "harmonic_anisotropy": (
                "nonzero on generic boundary points despite zero PDE residual"
            ),
            "boundary_preserving_bubble": "zero on every face",
        },
    }
    (OUTPUT_DIR / "iteration3_verification.json").write_text(
        json.dumps(metrics, indent=2) + "\n", encoding="utf-8"
    )

    # On x=(t,...,t), the bubble perturbation has PDE residual
    # 2*d*epsilon*(1-t^2)^(d-1). Plot it for epsilon=1.
    diagonal_coordinate = np.linspace(-1.0, 1.0, 501)
    bubble_residual = (
        2.0
        * DIMENSION
        * (1.0 - diagonal_coordinate**2) ** (DIMENSION - 1)
    )
    fig, axis = plt.subplots(figsize=(8, 4.5))
    axis.plot(diagonal_coordinate, bubble_residual, linewidth=2)
    axis.set_xlabel(r"diagonal coordinate $t$ in $x=(t,\ldots,t)$")
    axis.set_ylabel(r"PDE residual for $u=g+\prod_i(1-x_i^2)$")
    axis.set_title("Iteration 3: a boundary-exact perturbation fails the PDE")
    axis.grid(alpha=0.25)
    fig.tight_layout()
    fig.savefig(OUTPUT_DIR / "iteration3_sensitivity.png", dpi=180)
    plt.close(fig)


if __name__ == "__main__":
    main()
