"""Fit boundary-exact committor ansatzes by reduced-PDE collocation.

The ten-dimensional problem is invariant under rotations of x_2,...,x_10.
Writing s=x_1 and rho=sum(x_i**2, i=2..10) gives

  Lq = T(q_ss + 4 rho q_rhorho + 18 q_rho)
        - 4 s(s**2-1) q_s - 1.2 rho q_rho.

All random designs use a fixed seed.  Three nested symbolic families and three
fitting formulations are compared.  The final JSON/CSV artifacts are consumed
by validate_ansatz.py and documented in ansatz.md.
"""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pandas as pd
import sympy as sp
from scipy.optimize import least_squares

SEED = 20261018
T = 1.0 / 3.0
N_TRANSVERSE = 9
OUT = Path(__file__).resolve().parent


def sample_domain(n: int, rng: np.random.Generator) -> tuple[np.ndarray, np.ndarray]:
    """Stratified points in the exterior of A union B."""
    # A normal core plus uniform tails gives resolution at the saddle and wells.
    n_core = 3 * n // 4
    s = np.r_[np.clip(rng.normal(0.0, 1.15, n_core), -3.5, 3.5),
              rng.uniform(-4.0, 4.0, n - n_core)]
    rng.shuffle(s)
    potential_1d = (s**2 - 1.0) ** 2
    rho_boundary = np.maximum(0.0, (0.2 - potential_1d) / 0.3)

    # Resolve the near-boundary asymptotics and the far transverse region.
    z = rng.uniform(np.log(2.0e-3), np.log(25.0), n)
    rho = rho_boundary + np.exp(z)
    return s, rho


def symbolic_family(family: int):
    s, rho = sp.symbols("s rho", real=True)
    raw = sp.symbols(f"z0:{1 + family}", real=True)
    pos = [sp.exp(value) for value in raw]
    u = (s**2 - 1) ** 2 + sp.Rational(3, 10) * rho - sp.Rational(1, 5)

    # C2 odd switch.  Every point of either target boundary has |s|>0.743,
    # so eta is exactly sign(s) there.  Its quintic middle joins with zero
    # first and second derivatives at +/-0.7.
    switch_at = sp.Rational(7, 10)
    t = s / switch_at
    middle = sp.Rational(15, 8) * t - sp.Rational(5, 4) * t**3 + sp.Rational(3, 8) * t**5
    eta = sp.Piecewise((-1, s <= -switch_at), (middle, s < switch_at), (1, True))

    if family == 1:
        energy, a1 = pos
        f = eta * sp.log(1 + energy / u) + a1 * s
        names = ["E", "a1"]
    elif family == 2:
        energy, a1, b = pos
        f = eta * sp.log(1 + energy / u) + a1 * s / (1 + b * rho)
        names = ["E", "a1", "b"]
    elif family == 3:
        energy, a1, a3, b = pos
        f = (
            eta * sp.log(1 + energy / u)
            + (a1 * s + a3 * s**3) / (1 + b * rho)
        )
        names = ["E", "a1", "a3", "b"]
    else:
        raise ValueError(f"unknown family {family}")

    q = 1 / (1 + sp.exp(-f))
    fs = sp.diff(f, s)
    fr = sp.diff(f, rho)
    lf = (
        sp.Rational(1, 3) * (sp.diff(f, s, 2) + 4 * rho * sp.diff(f, rho, 2) + 18 * fr)
        - 4 * s * (s**2 - 1) * fs
        - sp.Rational(6, 5) * rho * fr
    )
    grad_sq = fs**2 + 4 * rho * fr**2
    score_residual = lf + sp.Rational(1, 3) * (1 - 2 * q) * grad_sq
    raw_residual = q * (1 - q) * score_residual
    qs = q * (1 - q) * fs
    fn = sp.lambdify((s, rho, *raw), (q, score_residual, raw_residual, qs), "numpy")
    return raw, names, f, fn


def unpack(values: np.ndarray) -> list[float]:
    return np.exp(values).tolist()


def fit_one(family: int, objective: str, train, eval_points) -> tuple[dict, object]:
    _, names, expression, fn = symbolic_family(family)
    if family == 1:
        initial = np.log(np.array([1.0, 2.0]))
    elif family == 2:
        initial = np.log(np.array([1.0, 2.0, 0.3]))
    else:
        initial = np.log(np.array([1.0, 2.0, 0.3, 0.5]))
    s_train, rho_train = train

    def residual(theta: np.ndarray) -> np.ndarray:
        q, score, raw_res, _ = fn(s_train, rho_train, *theta)
        if objective == "raw":
            fit_res = raw_res
        elif objective == "score":
            fit_res = score
        elif objective == "stabilized":
            # Raw PDE residual with a floor in the relative normalization.
            # This retains finite weight at the Dirichlet boundary without
            # allowing saturation (the failure mode of a raw-only fit).
            fit_res = raw_res / (q * (1 - q) + 0.05)
        else:
            raise ValueError(objective)
        # A very weak log-parameter regularizer only breaks flat directions.
        return np.r_[fit_res, 1.0e-4 * theta]

    result = least_squares(
        residual,
        initial,
        loss="soft_l1",
        f_scale=0.1,
        max_nfev=500,
        xtol=2.0e-10,
        ftol=2.0e-10,
        gtol=2.0e-10,
    )
    s_eval, rho_eval = eval_points
    q, score, raw_res, qs = fn(s_eval, rho_eval, *result.x)
    stabilized = raw_res / (q * (1 - q) + 0.05)
    interior = (q > 0.02) & (q < 0.98)
    params = dict(zip(names, unpack(result.x), strict=True))
    metrics = {
        "family": family,
        "objective": objective,
        "success": bool(result.success),
        "nfev": int(result.nfev),
        "cost": float(result.cost),
        "raw_rmse": float(np.sqrt(np.mean(raw_res**2))),
        "raw_mae": float(np.mean(np.abs(raw_res))),
        "raw_p99": float(np.quantile(np.abs(raw_res), 0.99)),
        "score_rmse_interior": float(np.sqrt(np.mean(score[interior] ** 2))),
        "stabilized_rmse": float(np.sqrt(np.mean(stabilized**2))),
        "monotonicity_violations": int(np.count_nonzero(qs < -1.0e-9)),
        "q_min": float(np.min(q)),
        "q_max": float(np.max(q)),
        "parameters": params,
        "theta": result.x.tolist(),
        "score_expression": str(expression),
    }
    return metrics, fn


def main() -> None:
    rng = np.random.default_rng(SEED)
    train = sample_domain(5000, rng)
    eval_points = sample_domain(20000, rng)
    records: list[dict] = []
    for family in (1, 2, 3):
        for objective in ("raw", "score", "stabilized"):
            metrics, _ = fit_one(family, objective, train, eval_points)
            records.append(metrics)
            print(
                family,
                objective,
                f"raw={metrics['raw_rmse']:.5g}",
                f"stabilized={metrics['stabilized_rmse']:.5g}",
                f"score_int={metrics['score_rmse_interior']:.5g}",
                metrics["parameters"],
            )

    # The stabilized formulation balances boundary and transition-region error.
    credible = [r for r in records if r["objective"] == "stabilized"]
    best = min(credible, key=lambda r: r["stabilized_rmse"])
    payload = {"seed": SEED, "best": best, "all_fits": records}
    (OUT / "fit_results.json").write_text(json.dumps(payload, indent=2) + "\n")

    table_rows = []
    for record in records:
        row = {key: value for key, value in record.items() if key not in {"parameters", "theta", "score_expression"}}
        row.update({f"param_{key}": value for key, value in record["parameters"].items()})
        table_rows.append(row)
    pd.DataFrame(table_rows).to_csv(OUT / "fit_comparison.csv", index=False)
    print("BEST", best)


if __name__ == "__main__":
    main()
