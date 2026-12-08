"""Trade off reference-value accuracy and continuous PDE residual."""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import sympy as sp
from scipy.optimize import least_squares

OUT = Path(__file__).resolve().parent
SEED = 20261018


def symbolic_model():
    s, rho = sp.symbols("s rho", real=True)
    z = sp.symbols("z0:6", real=True)
    energy, a1, a3, a2, b, power = [sp.exp(value) for value in z]
    a = sp.Rational(7, 10)
    t = s / a
    middle = sp.Rational(15, 8) * t - sp.Rational(5, 4) * t**3 + sp.Rational(3, 8) * t**5
    eta = sp.Piecewise((-1, s <= -a), (middle, s < a), (1, True))
    u = (s**2 - 1) ** 2 + sp.Rational(3, 10) * rho - sp.Rational(1, 5)
    score = eta * sp.log(1 + energy / u) + (a1 * s + a3 * s**3) / (
        (1 + a2 * s**2) * (1 + b * rho) ** power
    )
    q = 1 / (1 + sp.exp(-score))
    operator = (
        sp.Rational(1, 3) * (sp.diff(q, s, 2) + 4 * rho * sp.diff(q, rho, 2) + 18 * sp.diff(q, rho))
        - 4 * s * (s**2 - 1) * sp.diff(q, s)
        - sp.Rational(6, 5) * rho * sp.diff(q, rho)
    )
    return sp.lambdify((s, rho, *z), (q, operator), "numpy")


def main() -> None:
    rng = np.random.default_rng(SEED)
    payload = json.loads((OUT / "reference_fit_results.json").read_text())
    base = next(
        record for record in payload["all_fits"]
        if record["family"] == 3 and record["objective"] == "logit"
    )
    initial = np.asarray(base["theta"])
    fn = symbolic_model()
    reference = np.load(OUT / "reference_fine.npz")
    ss, rr = np.meshgrid(reference["s"], reference["r"], indexing="ij")
    u_grid = (ss**2 - 1.0) ** 2 + 0.3 * rr**2 - 0.2
    eligible = (u_grid > 0.002) & (np.abs(ss) < 3.5) & (rr < 8.0)
    indices = rng.choice(np.flatnonzero(eligible), 12000, replace=False)
    sd, rd = ss.ravel()[indices], rr.ravel()[indices]
    qd = reference["q"].ravel()[indices]

    spde = rng.uniform(-3.5, 3.5, 8000)
    rpde = rng.uniform(0.0, 8.0, 8000)
    upde = (spde**2 - 1.0) ** 2 + 0.3 * rpde**2 - 0.2
    keep = upde > 0.01
    spde, rpde = spde[keep], rpde[keep]

    # Fixed common evaluation design.
    se = rng.uniform(-3.5, 3.5, 30000)
    re = rng.uniform(0.0, 8.0, 30000)
    ue = (se**2 - 1.0) ** 2 + 0.3 * re**2 - 0.2
    keep = ue > 0.002
    se, re = se[keep], re[keep]

    records = []
    names = ["E", "a1", "a3", "a2", "b", "p"]
    for weight in (0.0, 0.005, 0.02, 0.05):
        def objective(theta: np.ndarray, weight: float = weight) -> np.ndarray:
            q_hat, _ = fn(sd, rd**2, *theta)
            if weight == 0.0:
                return q_hat - qd
            _, pde = fn(spde, rpde**2, *theta)
            return np.r_[q_hat - qd, weight * pde]

        result = least_squares(
            objective,
            initial,
            loss="soft_l1",
            f_scale=0.03,
            max_nfev=200,
            xtol=2.0e-10,
            ftol=2.0e-10,
            gtol=2.0e-10,
        )
        q_data, _ = fn(sd, rd**2, *result.x)
        _, pde_eval = fn(se, re**2, *result.x)
        record = {
            "pde_weight": weight,
            "success": bool(result.success),
            "nfev": int(result.nfev),
            "reference_rmse": float(np.sqrt(np.mean((q_data - qd) ** 2))),
            "reference_mae": float(np.mean(np.abs(q_data - qd))),
            "pde_rmse": float(np.sqrt(np.mean(pde_eval**2))),
            "pde_mae": float(np.mean(np.abs(pde_eval))),
            "pde_p95": float(np.quantile(np.abs(pde_eval), 0.95)),
            "pde_p99": float(np.quantile(np.abs(pde_eval), 0.99)),
            "parameters": dict(zip(names, np.exp(result.x).tolist(), strict=True)),
            "theta": result.x.tolist(),
        }
        records.append(record)
        print(record)
    (OUT / "combined_fit_results.json").write_text(json.dumps({"seed": SEED, "fits": records}, indent=2) + "\n")


if __name__ == "__main__":
    main()
