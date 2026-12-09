"""Prune the fifth-degree ansatz and test a strong-form PDE refinement."""

from __future__ import annotations

import csv
import json
from pathlib import Path

import numpy as np
from scipy.optimize import least_squares

import analyze_ansatz as aa

OUT = Path(__file__).resolve().parent
SEED = 20261018


def load_points() -> tuple[tuple[np.ndarray, ...], tuple[np.ndarray, ...]]:
    data = np.load(OUT / "reference_solution.npz")
    s, u, q, free = data["s"], data["u"], data["q"], data["free"]
    ss, uu = np.meshgrid(s, u, indexing="ij")
    da, db = aa.squared_distances(ss, uu)
    flat = np.flatnonzero(free & (da > 0.015) & (db > 0.015))
    rng = np.random.default_rng(SEED)
    rng.shuffle(flat)
    n_train = min(28000, int(0.65 * flat.size))
    ti, vi = flat[:n_train], flat[n_train:]
    train = ss.ravel()[ti], uu.ravel()[ti], q.ravel()[ti]
    valid = ss.ravel()[vi], uu.ravel()[vi], q.ravel()[vi]
    return train, valid


def errors(
    points: tuple[np.ndarray, ...], log_c: float, coef: np.ndarray, modes: list[tuple[int, int]]
) -> tuple[float, float, float]:
    s, u, q = points
    residual = aa.predict(s, u, log_c, coef, modes) - q
    return (
        float(np.sqrt(np.mean(residual**2))),
        float(np.mean(np.abs(residual))),
        float(np.max(np.abs(residual))),
    )


def main() -> None:
    rng = np.random.default_rng(SEED + 1)
    train, valid = load_points()
    stored = json.loads((OUT / "fit_parameters.json").read_text())
    full = stored["fits"][stored["selected"]]
    full_modes = [tuple(x) for x in full["modes"]]
    full_coef = np.asarray(full["coefficients"])

    # Magnitude pruning followed by a complete direct refit, not coefficient truncation.
    sparse_modes = [mode for mode, value in zip(full_modes, full_coef, strict=True) if abs(value) >= 0.15]
    sparse_log_c, sparse_coef = aa.fit_direct(*train, sparse_modes, robust=False)

    # Strong-form refinement of the full candidate. Reference and PDE blocks are
    # separately nondimensionalized to keep either from dominating by raw units.
    select = rng.choice(train[0].size, size=7000, replace=False)
    anchor = tuple(x[select] for x in train)
    cs = rng.uniform(aa.S0 + 0.025, aa.S1 - 0.025, 7000)
    cu = rng.uniform(aa.U0 + 0.025, aa.U1 - 0.025, 7000)
    da, db = aa.squared_distances(cs, cu)
    keep = (da > 0.04) & (db > 0.04)
    cs, cu = cs[keep], cu[keep]

    def combined(par: np.ndarray) -> np.ndarray:
        reference_block = (
            aa.predict(anchor[0], anchor[1], par[0], par[1:], full_modes) - anchor[2]
        ) / 0.02
        pde_block = aa.pde_residual(cs, cu, par[0], par[1:], full_modes) / 100.0
        return np.r_[reference_block, pde_block]

    x0 = np.r_[full["log_c"], full_coef]
    refined = least_squares(combined, x0, loss="soft_l1", f_scale=1.0, max_nfev=70, verbose=0)

    rows = []
    for name, log_c, coef, mode_list in (
        ("full_reference_fit", float(full["log_c"]), full_coef, full_modes),
        ("sparse_reference_fit", sparse_log_c, sparse_coef, sparse_modes),
        ("full_reference_plus_pde", float(refined.x[0]), refined.x[1:], full_modes),
    ):
        pde = aa.pde_residual(cs, cu, log_c, coef, mode_list)
        rows.append(
            {
                "name": name,
                "parameter_count": 1 + len(coef),
                "c": float(np.exp(log_c)),
                "train_rmse": errors(train, log_c, coef, mode_list)[0],
                "validation_rmse": errors(valid, log_c, coef, mode_list)[0],
                "validation_mae": errors(valid, log_c, coef, mode_list)[1],
                "validation_max_abs": errors(valid, log_c, coef, mode_list)[2],
                "pde_rms": float(np.sqrt(np.mean(pde**2))),
                "pde_median_abs": float(np.median(np.abs(pde))),
            }
        )
    with (OUT / "refinement_metrics.csv").open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    output = {
        "sparse": {
            "log_c": sparse_log_c,
            "c": float(np.exp(sparse_log_c)),
            "modes": sparse_modes,
            "coefficients": sparse_coef.tolist(),
        },
        "pde_refined": {
            "log_c": float(refined.x[0]),
            "c": float(np.exp(refined.x[0])),
            "modes": full_modes,
            "coefficients": refined.x[1:].tolist(),
        },
        "metrics": rows,
    }
    (OUT / "refinement_parameters.json").write_text(json.dumps(output, indent=2))
    print(json.dumps(output, indent=2))


if __name__ == "__main__":
    main()
