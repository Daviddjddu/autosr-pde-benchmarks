"""Test whether potential-derived terms improve the constrained ansatz compactly."""

from __future__ import annotations

import csv
import json
from pathlib import Path

import numpy as np
from scipy.optimize import least_squares, minimize_scalar

import analyze_ansatz as aa
import refine_ansatz as ra

OUT = Path(__file__).resolve().parent


def physical_features(s: np.ndarray, u: np.ndarray, count: int) -> np.ndarray:
    aa0 = np.array([-1.0, -1.0, -6.5, 0.7])
    bb = np.array([0.0, 0.0, 11.0, 0.6])
    cc = np.array([-10.0, -10.0, -6.5, 0.7])
    dd = np.array([-200.0, -100.0, -170.0, 15.0])
    xx = np.array([1.0, 0.0, -0.5, -1.0])
    yy = np.array([0.0, 0.5, 1.5, 1.0])
    columns = []
    for a, b, c, d, x, y in zip(aa0, bb, cc, dd, xx, yy, strict=True):
        ds, du = s - x, u - y
        columns.append(d * np.exp(a * ds**2 + b * ds * du + c * du**2) / aa.T)
    columns.append(9.0 * np.sin(10.0 * np.pi * s) * np.sin(10.0 * np.pi * u) / aa.T)
    # First-order high-temperature correctors are driven by the two components
    # of grad(V_rugged), rather than by V_rugged alone.
    columns.append(9.0 * np.cos(10.0 * np.pi * s) * np.sin(10.0 * np.pi * u) / aa.T)
    columns.append(9.0 * np.sin(10.0 * np.pi * s) * np.cos(10.0 * np.pi * u) / aa.T)
    return np.column_stack(columns[-count:] if count == 1 else columns[:count])


def predict(
    s: np.ndarray,
    u: np.ndarray,
    log_c: float,
    coef: np.ndarray,
    mode_list: list[tuple[int, int]],
    physical_count: int,
) -> np.ndarray:
    gate, ratio = aa.gate_and_logratio(s, u, log_c)
    n_cos = len(mode_list)
    z = gate * ratio + aa.features(s, u, mode_list) @ coef[:n_cos]
    z += gate * (physical_features(s, u, physical_count) @ coef[n_cos:])
    return aa.expit_stable(z)


def fit(
    points: tuple[np.ndarray, ...], degree: int, physical_count: int, robust: bool = False
) -> tuple[float, np.ndarray, list[tuple[int, int]]]:
    s, u, q = points
    mode_list = aa.modes(degree)

    def profile(log_c: float) -> tuple[float, np.ndarray]:
        gate, ratio = aa.gate_and_logratio(s, u, log_c)
        design = np.column_stack(
            [aa.features(s, u, mode_list), gate[:, None] * physical_features(s, u, physical_count)]
        )
        target = np.log(np.clip(q, 1e-5, 1 - 1e-5) / np.clip(1 - q, 1e-5, 1 - 1e-5))
        coef = np.linalg.lstsq(design, target - gate * ratio, rcond=None)[0]
        error = predict(s, u, log_c, coef, mode_list, physical_count) - q
        return float(np.mean(error**2)), coef

    scalar = minimize_scalar(lambda x: profile(x)[0], bounds=(-8, 12), method="bounded")
    x0 = np.r_[scalar.x, profile(float(scalar.x))[1]]
    result = least_squares(
        lambda x: predict(s, u, x[0], x[1:], mode_list, physical_count) - q,
        x0,
        loss="soft_l1" if robust else "linear",
        f_scale=0.01,
        max_nfev=120,
    )
    return float(result.x[0]), result.x[1:], mode_list


def pde_residual(
    s: np.ndarray,
    u: np.ndarray,
    log_c: float,
    coef: np.ndarray,
    modes: list[tuple[int, int]],
    physical_count: int,
    h: float = 5e-4,
) -> np.ndarray:
    args = (log_c, coef, modes, physical_count)
    q0 = predict(s, u, *args)
    qsp, qsm = predict(s + h, u, *args), predict(s - h, u, *args)
    qup, qum = predict(s, u + h, *args), predict(s, u - h, *args)
    qs, qu = (qsp - qsm) / (2 * h), (qup - qum) / (2 * h)
    lap = (qsp + qsm + qup + qum - 4 * q0) / h**2
    vs, vu = aa.grad_potential(s, u)
    return aa.T * lap - vs * qs - vu * qu


def main() -> None:
    train, valid = ra.load_points()
    rng = np.random.default_rng(20261020)
    cs = rng.uniform(aa.S0 + 0.025, aa.S1 - 0.025, 9000)
    cu = rng.uniform(aa.U0 + 0.025, aa.U1 - 0.025, 9000)
    da, db = aa.squared_distances(cs, cu)
    keep = (da > 0.04) & (db > 0.04)
    cs, cu = cs[keep], cu[keep]
    results = []
    parameters = {}
    for degree, physical_count, robust, name in (
        (5, 1, False, "quintic_plus_rugged"),
        (4, 5, False, "quartic_plus_all_potential_terms"),
        (4, 5, True, "quartic_plus_all_potential_terms_robust"),
        (4, 7, False, "quartic_plus_potential_and_rugged_correctors"),
        (5, 5, False, "quintic_plus_all_potential_terms"),
    ):
        log_c, coef, mode_list = fit(train, degree, physical_count, robust=robust)
        predicted = predict(valid[0], valid[1], log_c, coef, mode_list, physical_count)
        error = predicted - valid[2]
        pde = pde_residual(cs, cu, log_c, coef, mode_list, physical_count)
        results.append(
            {
                "name": name,
                "parameter_count": 1 + len(coef),
                "c": float(np.exp(log_c)),
                "validation_rmse": float(np.sqrt(np.mean(error**2))),
                "validation_mae": float(np.mean(np.abs(error))),
                "validation_max_abs": float(np.max(np.abs(error))),
                "pde_rms": float(np.sqrt(np.mean(pde**2))),
                "pde_median_abs": float(np.median(np.abs(pde))),
            }
        )
        parameters[name] = {
            "log_c": log_c,
            "c": float(np.exp(log_c)),
            "modes": mode_list,
            "physical_count": physical_count,
            "coefficients": coef.tolist(),
        }
    with (OUT / "physics_feature_metrics.csv").open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(results[0]))
        writer.writeheader()
        writer.writerows(results)
    (OUT / "physics_feature_parameters.json").write_text(
        json.dumps({"metrics": results, "parameters": parameters}, indent=2)
    )
    print(json.dumps(results, indent=2))


if __name__ == "__main__":
    main()
