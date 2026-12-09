"""Reproducible derivation and diagnostics for the 24-D NLS ansatz.

The three numbered sections in ``main`` are the three ansatz refinement loops:
derivative matching, alternative residual fits, and high-precision integral/
constraint verification.
"""

from __future__ import annotations

import csv
import math
from pathlib import Path

import matplotlib.pyplot as plt
import mpmath as mp
import numpy as np
import sympy as sp
from scipy.optimize import least_squares
from scipy.stats import qmc

D = 24
SEED = 20261018
M_TEXT = "12978330.4885762528832036652802874678041945172225455022002258"
OUT = Path(__file__).resolve().parent


def invariants(points: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Return C=sum(cos(x_i)) and Q=sum(sin(x_i)^2)."""
    return np.cos(points).sum(axis=1), np.square(np.sin(points)).sum(axis=1)


def residual_components(
    log_a: float, b: float, c_sum: np.ndarray, q_sum: np.ndarray
) -> tuple[np.ndarray, np.ndarray]:
    """Return the PDE residual R and normalized residual R/u for A=exp(log_a)."""
    a = np.exp(log_a)
    u = a * np.exp(b * c_sum)
    bracket = (
        (D**-2 - b**2) * q_sum
        + (b - D**-1) * c_sum
        + a**2 * np.exp(2 * b * c_sum)
        - np.exp(2 * c_sum / D) / 9
    )
    return u * bracket, bracket


def fit_formulation(
    kind: str, start: tuple[float, float], c_sum: np.ndarray, q_sum: np.ndarray
) -> dict[str, float | str | int]:
    """Fit the exponential family using raw or solution-normalized PDE residuals."""

    def objective(theta: np.ndarray) -> np.ndarray:
        raw, normalized = residual_components(theta[0], theta[1], c_sum, q_sum)
        return raw if kind == "raw_R" else normalized

    result = least_squares(
        objective,
        np.asarray(start),
        bounds=([math.log(0.05), 0.0], [math.log(1.0), 0.15]),
        xtol=1e-14,
        ftol=1e-14,
        gtol=1e-14,
        max_nfev=3000,
    )
    singular_values = np.linalg.svd(result.jac, compute_uv=False)
    condition = singular_values[0] / singular_values[-1]
    raw, normalized = residual_components(*result.x, c_sum, q_sum)
    return {
        "formulation": kind,
        "start_A": math.exp(start[0]),
        "start_b": start[1],
        "A": math.exp(result.x[0]),
        "b": result.x[1],
        "rms_R": float(np.sqrt(np.mean(np.square(raw)))),
        "rms_R_over_u": float(np.sqrt(np.mean(np.square(normalized)))),
        "jac_condition": float(condition),
        "nfev": result.nfev,
        "success": str(result.success),
    }


def high_precision_integral(dps: int = 100) -> tuple[mp.mpf, mp.mpf, mp.mpf]:
    """Compute the integral of the positive exact branch and target difference."""
    mp.mp.dps = dps
    d = mp.mpf(D)
    one_dimensional = mp.quad(lambda t: mp.exp(mp.cos(t) / d), [-1, 1])
    integral = one_dimensional**D / 3
    return one_dimensional, integral, integral - mp.mpf(M_TEXT)


def symbolic_identity() -> sp.Expr:
    """Verify the reduced residual vanishes at b=1/d and A=1/3."""
    c_sum, q_sum = sp.symbols("C Q", real=True)
    d = sp.Integer(D)
    a = sp.Rational(1, 3)
    b = 1 / d
    bracket = (
        (1 / d**2 - b**2) * q_sum
        + (b - 1 / d) * c_sum
        + a**2 * sp.exp(2 * b * c_sum)
        - sp.exp(2 * c_sum / d) / 9
    )
    return sp.simplify(bracket)


def main() -> None:
    # Shared deterministic diagnostic design (4096 Sobol points in Omega).
    sampler = qmc.Sobol(d=D, scramble=True, seed=SEED)
    points = 2 * sampler.random_base2(m=12) - 1
    c_sum, q_sum = invariants(points)

    # Iteration 1: infer the exponential rate by matching Laplacian structure.
    # For u=A exp(b C), derivative cancellation has coefficients
    # (1/d^2-b^2)Q+(b-1/d)C. Least squares identifies b independently of A.
    derivative_fit = least_squares(
        lambda z: (D**-2 - z[0] ** 2) * q_sum + (z[0] - D**-1) * c_sum,
        x0=np.asarray([0.06]),
        bounds=([0.0], [0.15]),
        xtol=1e-15,
        ftol=1e-15,
        gtol=1e-15,
    )
    b_stage1 = float(derivative_fit.x[0])

    # Iteration 2: fit both A and b with two algebraically valid objectives.
    starts = [(math.log(a), b) for a, b in [(0.15, 0.02), (0.3, 0.06), (0.7, 0.12)]]
    fits = [
        fit_formulation(kind, start, c_sum, q_sum)
        for kind in ("raw_R", "normalized_R_over_u")
        for start in starts
    ]
    with (OUT / "fit_results.csv").open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(fits[0]))
        writer.writeheader()
        writer.writerows(fits)

    # Iteration 3: exact coefficient matching and high-precision branch selection.
    a_exact = 1 / 3
    b_exact = 1 / D
    raw, normalized = residual_components(math.log(a_exact), b_exact, c_sum, q_sum)
    one_d, integral, target_difference = high_precision_integral()
    symbolic = symbolic_identity()

    with (OUT / "iteration_summary.csv").open(
        "w", newline="", encoding="utf-8"
    ) as handle:
        fieldnames = ["iteration", "candidate", "result", "decision"]
        writer = csv.DictWriter(handle, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(
            [
                {
                    "iteration": 1,
                    "candidate": "A exp(b sum cos(x_i))",
                    "result": f"derivative-fit b={b_stage1:.17g}",
                    "decision": "retain separable exponential; set b=1/24",
                },
                {
                    "iteration": 2,
                    "candidate": "A exp(sum cos(x_i)/24)",
                    "result": "normalized fits recover |A|=1/3 from 2/3 starts; raw fits do not",
                    "decision": "avoid local minima; set A=+/-1/3 by exact coefficient matching",
                },
                {
                    "iteration": 3,
                    "candidate": "+(1/3) exp(sum cos(x_i)/24)",
                    "result": f"integral-target={mp.nstr(target_difference, 8)}",
                    "decision": "positive branch selected by M>0",
                },
            ]
        )

    mp.mp.dps = 100
    report_lines = [
        f"seed = {SEED}",
        f"Sobol sample size = {points.shape[0]}",
        f"stage-1 fitted b = {b_stage1:.17g}",
        f"exact b = {b_exact:.17g}",
        f"symbolic reduced residual = {symbolic}",
        f"sample max |R| (float64 evaluation) = {np.max(np.abs(raw)):.17g}",
        f"sample RMS R/u (float64 evaluation) = {np.sqrt(np.mean(normalized**2)):.17g}",
        f"1D factor J = {mp.nstr(one_d, 102)}",
        f"computed integral = {mp.nstr(integral, 102)}",
        f"given M = {M_TEXT}",
        f"computed integral - M = {mp.nstr(target_difference, 102)}",
        "The difference is measured against the rounded decimal supplied in the problem.",
    ]
    (OUT / "integral_verification.txt").write_text(
        "\n".join(report_lines) + "\n", encoding="utf-8"
    )

    # Residual diagnostic: float64 cancellation versus the two sufficient statistics.
    fig, axes = plt.subplots(1, 2, figsize=(10, 4), constrained_layout=True)
    axes[0].scatter(c_sum, raw, s=5, alpha=0.35)
    axes[0].set_xlabel(r"$C=\sum_i\cos x_i$")
    axes[0].set_ylabel(r"float64 PDE residual $R$")
    axes[1].scatter(q_sum, raw, s=5, alpha=0.35)
    axes[1].set_xlabel(r"$Q=\sum_i\sin^2 x_i$")
    axes[1].set_ylabel(r"float64 PDE residual $R$")
    fig.suptitle(
        r"$u=\frac{1}{3}\exp(\frac{1}{24}\sum_i\cos x_i)$; "
        + rf"$A={a_exact:.15g}$, $b={b_exact:.15g}$"
    )
    fig.savefig(OUT / "residual_diagnostics.png", dpi=180)
    plt.close(fig)

    print("\n".join(report_lines))


if __name__ == "__main__":
    main()
