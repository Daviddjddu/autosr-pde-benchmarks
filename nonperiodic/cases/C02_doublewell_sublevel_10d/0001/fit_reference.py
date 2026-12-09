"""Fit compact boundary-exact expressions to the reduced-PDE reference."""

from __future__ import annotations

import json
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.interpolate import RegularGridInterpolator
from scipy.optimize import least_squares

OUT = Path(__file__).resolve().parent
SEED = 20261018


def eta(s: np.ndarray) -> np.ndarray:
    a = 0.7
    t = s / a
    middle = 15.0 * t / 8.0 - 5.0 * t**3 / 4.0 + 3.0 * t**5 / 8.0
    return np.where(s <= -a, -1.0, np.where(s < a, middle, 1.0))


def evaluate(family: int, theta: np.ndarray, s: np.ndarray, r: np.ndarray):
    values = np.exp(theta)
    rho = r**2
    u = (s**2 - 1.0) ** 2 + 0.3 * rho - 0.2
    u_safe = np.where(u > 0.0, u, np.nan)
    if family == 1:
        energy, a1, b, power = values
        numerator = a1 * s
    elif family == 2:
        energy, a1, a3, b, power = values
        numerator = a1 * s + a3 * s**3
    elif family == 3:
        energy, a1, a3, a2, b, power = values
        numerator = (a1 * s + a3 * s**3) / (1.0 + a2 * s**2)
    elif family == 4:
        energy, a1, b1, p1, a3, b3, p3, a2 = values
        numerator = (
            a1 * s / (1.0 + b1 * rho) ** p1
            + a3 * s**3 / (1.0 + b3 * rho) ** p3
        ) / (1.0 + a2 * s**2)
    else:
        raise ValueError(family)
    if family == 4:
        score = eta(s) * np.log1p(energy / u_safe) + numerator
    else:
        score = eta(s) * np.log1p(energy / u_safe) + numerator / (1.0 + b * rho) ** power
    q = 1.0 / (1.0 + np.exp(-np.clip(score, -700.0, 700.0)))
    return q, score


def parameter_names(family: int) -> list[str]:
    return {
        1: ["E", "a1", "b", "p"],
        2: ["E", "a1", "a3", "b", "p"],
        3: ["E", "a1", "a3", "a2", "b", "p"],
        4: ["E", "a1", "b1", "p1", "a3", "b3", "p3", "a2"],
    }[family]


def main() -> None:
    fine = np.load(OUT / "reference_fine.npz")
    coarse = np.load(OUT / "reference_coarse.npz")
    s_grid, r_grid, q_grid = fine["s"], fine["r"], fine["q"]
    ss, rr = np.meshgrid(s_grid, r_grid, indexing="ij")
    potential = (ss**2 - 1.0) ** 2 + 0.3 * rr**2
    domain = potential > 0.2
    # Avoid fitting the imposed outer truncations; include boundary-adjacent cells.
    eligible = domain & (np.abs(ss) <= 3.5) & (rr <= 8.0)
    flat = np.flatnonzero(eligible)
    rng = np.random.default_rng(SEED)
    chosen = rng.choice(flat, size=30000, replace=False)
    s_fit, r_fit, q_fit = ss.ravel()[chosen], rr.ravel()[chosen], q_grid.ravel()[chosen]

    records: list[dict] = []
    best_result = None
    for family in (1, 2, 3, 4):
        n_params = len(parameter_names(family))
        base = np.array([0.15, 4.5, 0.5, 0.12, 0.5, 0.12])
        if family == 1:
            initial = np.log(base[[0, 1, 4, 5]])
        elif family == 2:
            initial = np.log(base[[0, 1, 2, 4, 5]])
        elif family == 3:
            initial = np.log(base[:n_params])
        else:
            initial = np.log(np.array([0.04, 3.5, 20.0, 0.3, 0.2, 20.0, 0.3, 0.8]))
        for objective in ("q", "logit", "balanced"):
            def residual(
                theta: np.ndarray,
                family: int = family,
                objective: str = objective,
            ) -> np.ndarray:
                q_hat, score_hat = evaluate(family, theta, s_fit, r_fit)
                if objective == "q":
                    fit_res = q_hat - q_fit
                elif objective == "logit":
                    clipped = np.clip(q_fit, 2.0e-3, 1.0 - 2.0e-3)
                    target_score = np.log(clipped / (1.0 - clipped))
                    # Censor target logits where the reference is effectively fixed.
                    weight = np.sqrt(np.clip(q_fit * (1.0 - q_fit), 0.01, None))
                    fit_res = weight * (score_hat - target_score)
                else:
                    fit_res = (q_hat - q_fit) / np.sqrt(q_fit * (1.0 - q_fit) + 0.02)
                return np.r_[fit_res, 1.0e-5 * theta]

            result = least_squares(
                residual,
                initial,
                loss="soft_l1",
                f_scale=0.02 if objective != "logit" else 0.1,
                max_nfev=400,
                xtol=1.0e-11,
                ftol=1.0e-11,
                gtol=1.0e-11,
            )
            q_hat, _ = evaluate(family, result.x, s_fit, r_fit)
            abs_error = np.abs(q_hat - q_fit)
            names = parameter_names(family)
            record = {
                "family": family,
                "objective": objective,
                "success": bool(result.success),
                "nfev": int(result.nfev),
                "rmse_q": float(np.sqrt(np.mean(abs_error**2))),
                "mae_q": float(np.mean(abs_error)),
                "p95_q": float(np.quantile(abs_error, 0.95)),
                "max_q": float(np.max(abs_error)),
                "parameters": dict(zip(names, np.exp(result.x).tolist(), strict=True)),
                "theta": result.x.tolist(),
            }
            records.append(record)
            print(family, objective, record)
            if best_result is None or record["rmse_q"] < best_result[0]["rmse_q"]:
                best_result = (record, result.x.copy())

    assert best_result is not None
    best, theta = best_result

    # Independent discretization check at reproducible random domain points.
    check_s = rng.uniform(-3.5, 3.5, 20000)
    check_r = rng.uniform(0.0, 8.0, 20000)
    check_v = (check_s**2 - 1.0) ** 2 + 0.3 * check_r**2
    keep = check_v > 0.2
    points = np.c_[check_s[keep], check_r[keep]]
    fine_interp = RegularGridInterpolator((s_grid, r_grid), q_grid)(points)
    coarse_interp = RegularGridInterpolator((coarse["s"], coarse["r"]), coarse["q"])(points)
    convergence = {
        "coarse_fine_rmse": float(np.sqrt(np.mean((fine_interp - coarse_interp) ** 2))),
        "coarse_fine_mae": float(np.mean(np.abs(fine_interp - coarse_interp))),
        "coarse_fine_p95": float(np.quantile(np.abs(fine_interp - coarse_interp), 0.95)),
    }
    payload = {"seed": SEED, "best": best, "convergence": convergence, "all_fits": records}
    (OUT / "reference_fit_results.json").write_text(json.dumps(payload, indent=2) + "\n")

    table = []
    for record in records:
        row = {key: value for key, value in record.items() if key not in {"parameters", "theta"}}
        row.update({f"param_{key}": value for key, value in record["parameters"].items()})
        table.append(row)
    pd.DataFrame(table).to_csv(OUT / "reference_fit_comparison.csv", index=False)

    q_model, _ = evaluate(best["family"], theta, ss, rr)
    q_model[~domain] = np.nan
    error = q_model - q_grid
    fig, axes = plt.subplots(1, 2, figsize=(12.0, 4.6), constrained_layout=True)
    levels = np.linspace(0.0, 1.0, 11)
    im0 = axes[0].contourf(s_grid, r_grid, q_model.T, levels=levels, cmap="coolwarm")
    axes[0].contour(s_grid, r_grid, potential.T, levels=[0.2], colors="black")
    fig.colorbar(im0, ax=axes[0], label="ansatz q")
    limit = np.nanquantile(np.abs(error[(np.abs(ss) <= 3.5) & (rr <= 8.0)]), 0.99)
    im1 = axes[1].pcolormesh(s_grid, r_grid, error.T, cmap="RdBu_r", vmin=-limit, vmax=limit, shading="auto")
    fig.colorbar(im1, ax=axes[1], label="ansatz - reference")
    formula = r"$q=\sigma[\eta(s)\log(1+E/u)+P(s)/(1+b r^2)^p]$"
    parameter_text = ", ".join(f"{key}={value:.4g}" for key, value in best["parameters"].items())
    for ax in axes:
        ax.set(xlabel=r"$s=x_1$", ylabel=r"$r=(\sum_{i=2}^{10}x_i^2)^{1/2}$", xlim=(-3.5, 3.5), ylim=(0, 8))
    axes[0].set_title("Final symbolic ansatz")
    axes[1].set_title("Error against reduced-PDE reference")
    fig.suptitle(formula + "\n" + parameter_text, fontsize=10)
    fig.savefig(OUT / "ansatz_diagnostics.png", dpi=180)
    plt.close(fig)
    print("BEST", best)
    print("CONVERGENCE", convergence)


if __name__ == "__main__":
    main()
