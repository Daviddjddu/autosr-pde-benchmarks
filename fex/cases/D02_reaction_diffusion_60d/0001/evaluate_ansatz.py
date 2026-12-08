"""Fit and diagnose three successive symmetric ansatzes for the 60D PDE."""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from numpy.typing import NDArray
from scipy.optimize import least_squares

DIM = 60
SEED = 20261018
OUT = Path(__file__).resolve().parent


@dataclass(frozen=True)
class FitResult:
    candidate: str
    formulation: str
    coefficients: NDArray[np.float64]
    pde_rms: float
    pde_max: float
    boundary_rms: float
    boundary_max: float
    solution_rms: float
    solution_max: float
    condition_number: float


def forcing(x: NDArray[np.float64]) -> NDArray[np.float64]:
    """Right-hand side for nu=mu=1."""
    return np.sum(x**3, axis=1) - 6.0 * np.sum(x, axis=1)


def exact_solution(x: NDArray[np.float64]) -> NDArray[np.float64]:
    return np.sum(x**3, axis=1)


def make_points(
    rng: np.random.Generator, n_interior: int, n_face_each: int
) -> tuple[NDArray[np.float64], NDArray[np.float64]]:
    interior = rng.random((n_interior, DIM))
    face_blocks = []
    for coordinate in range(DIM):
        for side in (0.0, 1.0):
            block = rng.random((n_face_each, DIM))
            block[:, coordinate] = side
            face_blocks.append(block)
    return interior, np.vstack(face_blocks)


def radial_design(
    x: NDArray[np.float64], operator: bool
) -> NDArray[np.float64]:
    """Basis [||x||^3, ||x||^2, 1], optionally after (-Delta+1)."""
    radius = np.linalg.norm(x, axis=1)
    if not operator:
        return np.column_stack((radius**3, radius**2, np.ones(x.shape[0])))
    return np.column_stack(
        (
            radius**3 - 3.0 * (DIM + 1) * radius,
            radius**2 - 2.0 * DIM,
            np.ones(x.shape[0]),
        )
    )


def power_sum_design(
    x: NDArray[np.float64], operator: bool
) -> NDArray[np.float64]:
    """Basis [sum x_i^3, sum x_i^2, sum x_i, 1], with PDE operator."""
    s1 = np.sum(x, axis=1)
    s2 = np.sum(x**2, axis=1)
    s3 = np.sum(x**3, axis=1)
    if not operator:
        return np.column_stack((s3, s2, s1, np.ones(x.shape[0])))
    return np.column_stack(
        (s3 - 6.0 * s1, s2 - 2.0 * DIM, s1, np.ones(x.shape[0]))
    )


def fit_coefficients(
    a_pde: NDArray[np.float64],
    y_pde: NDArray[np.float64],
    a_bc: NDArray[np.float64],
    y_bc: NDArray[np.float64],
    formulation: str,
) -> tuple[NDArray[np.float64], float]:
    if formulation == "direct":
        pde_scale = 1.0
        bc_scale = 1.0
    else:
        pde_scale = float(np.sqrt(np.mean(y_pde**2)))
        bc_scale = float(np.sqrt(np.mean(y_bc**2)))
    design = np.vstack((a_pde / pde_scale, a_bc / bc_scale))
    target = np.concatenate((y_pde / pde_scale, y_bc / bc_scale))
    condition = float(np.linalg.cond(design))
    if formulation in {"direct", "balanced"}:
        coefficients, *_ = np.linalg.lstsq(design, target, rcond=None)
    elif formulation == "robust-balanced":
        initial, *_ = np.linalg.lstsq(design, target, rcond=None)
        result = least_squares(
            lambda theta: design @ theta - target,
            initial,
            loss="soft_l1",
            f_scale=0.1,
            max_nfev=5000,
        )
        if not result.success:
            raise RuntimeError(result.message)
        coefficients = result.x
    else:
        raise ValueError(f"Unknown formulation: {formulation}")
    return coefficients, condition


def evaluate_fit(
    candidate: str,
    formulation: str,
    coefficients: NDArray[np.float64],
    condition: float,
    design_function,
    interior: NDArray[np.float64],
    boundary: NDArray[np.float64],
) -> FitResult:
    pde_error = design_function(interior, True) @ coefficients - forcing(interior)
    boundary_error = (
        design_function(boundary, False) @ coefficients - exact_solution(boundary)
    )
    solution_error = (
        design_function(interior, False) @ coefficients - exact_solution(interior)
    )
    return FitResult(
        candidate=candidate,
        formulation=formulation,
        coefficients=coefficients,
        pde_rms=float(np.sqrt(np.mean(pde_error**2))),
        pde_max=float(np.max(np.abs(pde_error))),
        boundary_rms=float(np.sqrt(np.mean(boundary_error**2))),
        boundary_max=float(np.max(np.abs(boundary_error))),
        solution_rms=float(np.sqrt(np.mean(solution_error**2))),
        solution_max=float(np.max(np.abs(solution_error))),
        condition_number=condition,
    )


def coefficient_string(values: NDArray[np.float64]) -> str:
    return ";".join(f"{value:.16g}" for value in values)


def save_results(results: list[FitResult]) -> None:
    header = (
        "candidate,formulation,coefficients,pde_rms,pde_max,boundary_rms,"
        "boundary_max,solution_rms,solution_max,condition_number\n"
    )
    rows = []
    for item in results:
        rows.append(
            f"{item.candidate},{item.formulation},"
            f'"{coefficient_string(item.coefficients)}",'
            f"{item.pde_rms:.16g},{item.pde_max:.16g},"
            f"{item.boundary_rms:.16g},{item.boundary_max:.16g},"
            f"{item.solution_rms:.16g},{item.solution_max:.16g},"
            f"{item.condition_number:.16g}\n"
        )
    (OUT / "fit_results.csv").write_text(header + "".join(rows), encoding="utf-8")


def make_plots(
    results: list[FitResult],
    final_coefficients: NDArray[np.float64],
    evaluation_points: NDArray[np.float64],
) -> None:
    labels = [f"{r.candidate}\n{r.formulation}" for r in results]
    x_positions = np.arange(len(results))
    fig, ax = plt.subplots(figsize=(10, 5.5))
    floor = 1e-16
    ax.semilogy(
        x_positions,
        np.maximum([r.pde_rms for r in results], floor),
        "o-",
        label="PDE RMS",
    )
    ax.semilogy(
        x_positions,
        np.maximum([r.boundary_rms for r in results], floor),
        "s-",
        label="boundary RMS",
    )
    ax.semilogy(
        x_positions,
        np.maximum([r.solution_rms for r in results], floor),
        "^-",
        label="solution RMS",
    )
    ax.set_xticks(x_positions, labels, rotation=25, ha="right")
    ax.set_ylabel("held-out error (log scale)")
    ax.set_title("Successive ansatz and fitting-formulation diagnostics")
    ax.grid(True, which="both", alpha=0.25)
    ax.legend()
    fig.tight_layout()
    fig.savefig(OUT / "candidate_errors.png", dpi=180)
    plt.close(fig)

    predicted = power_sum_design(evaluation_points, False) @ final_coefficients
    reference = exact_solution(evaluation_points)
    low = float(min(np.min(predicted), np.min(reference)))
    high = float(max(np.max(predicted), np.max(reference)))
    fig, ax = plt.subplots(figsize=(6.5, 6.0))
    ax.scatter(reference, predicted, s=8, alpha=0.35)
    ax.plot([low, high], [low, high], "k--", linewidth=1)
    ax.set_xlabel(r"exact $\sum_i x_i^3$")
    ax.set_ylabel("ansatz prediction")
    ax.set_title("Final fitted power-sum ansatz parity")
    parameter_text = (
        r"$u=a\sum_i x_i^3+b\sum_i x_i^2+c\sum_i x_i+e$"
        "\n"
        + ", ".join(
            f"{name}={value:.8g}"
            for name, value in zip("abce", final_coefficients, strict=True)
        )
    )
    ax.text(
        0.03,
        0.97,
        parameter_text,
        transform=ax.transAxes,
        va="top",
        fontsize=9,
        bbox={"facecolor": "white", "alpha": 0.85, "edgecolor": "0.7"},
    )
    ax.grid(True, alpha=0.2)
    fig.tight_layout()
    fig.savefig(OUT / "final_parity.png", dpi=180)
    plt.close(fig)


def main() -> None:
    rng = np.random.default_rng(SEED)
    train_interior, train_boundary = make_points(rng, 4096, 64)
    test_interior, test_boundary = make_points(rng, 8192, 128)
    formulations = ("direct", "balanced", "robust-balanced")
    results: list[FitResult] = []

    # Revision 1: permutation-invariant but overly radial family.
    # Revision 2: coordinatewise power sums informed by the forcing/boundary.
    families = (
        ("radial", radial_design),
        ("power-sum", power_sum_design),
    )
    fitted: dict[tuple[str, str], NDArray[np.float64]] = {}
    for candidate, design_function in families:
        a_pde = design_function(train_interior, True)
        a_bc = design_function(train_boundary, False)
        for formulation in formulations:
            coefficients, condition = fit_coefficients(
                a_pde,
                forcing(train_interior),
                a_bc,
                exact_solution(train_boundary),
                formulation,
            )
            fitted[(candidate, formulation)] = coefficients
            results.append(
                evaluate_fit(
                    candidate,
                    formulation,
                    coefficients,
                    condition,
                    design_function,
                    test_interior,
                    test_boundary,
                )
            )

    # Revision 3: remove zero coefficients from the exact power-sum result.
    exact_coefficients = np.array([1.0, 0.0, 0.0, 0.0])
    results.append(
        evaluate_fit(
            "exact-simplified",
            "analytic",
            exact_coefficients,
            1.0,
            power_sum_design,
            test_interior,
            test_boundary,
        )
    )
    save_results(results)
    make_plots(
        results,
        fitted[("power-sum", "balanced")],
        test_interior[:2000],
    )


if __name__ == "__main__":
    main()
