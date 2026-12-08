"""Continuous-operator and structural checks for the selected ansatz."""

from __future__ import annotations

import json
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import sympy as sp

OUT = Path(__file__).resolve().parent
SEED = 20261018


def selected_record() -> dict:
    payload = json.loads((OUT / "combined_fit_results.json").read_text())
    match = [record for record in payload["fits"] if record["pde_weight"] == 0.02]
    if len(match) != 1:
        raise RuntimeError("expected one combined fit with PDE weight 0.02")
    return match[0]


def symbolic_ansatz(parameters: dict[str, float]):
    s, rho = sp.symbols("s rho", real=True)
    a = sp.Rational(7, 10)
    t = s / a
    middle = sp.Rational(15, 8) * t - sp.Rational(5, 4) * t**3 + sp.Rational(3, 8) * t**5
    eta = sp.Piecewise((-1, s <= -a), (middle, s < a), (1, True))
    u = (s**2 - 1) ** 2 + sp.Rational(3, 10) * rho - sp.Rational(1, 5)
    energy = parameters["E"]
    numerator = parameters["a1"] * s + parameters["a3"] * s**3
    denominator = (1 + parameters["a2"] * s**2) * (1 + parameters["b"] * rho) ** parameters["p"]
    score = eta * sp.log(1 + energy / u) + numerator / denominator
    q = 1 / (1 + sp.exp(-score))
    operator = (
        sp.Rational(1, 3) * (sp.diff(q, s, 2) + 4 * rho * sp.diff(q, rho, 2) + 18 * sp.diff(q, rho))
        - 4 * s * (s**2 - 1) * sp.diff(q, s)
        - sp.Rational(6, 5) * rho * sp.diff(q, rho)
    )
    qs = sp.diff(q, s)
    fn = sp.lambdify((s, rho), (q, operator, qs), "numpy")
    return score, q, operator, fn


def main() -> None:
    selected = selected_record()
    parameters = selected["parameters"]
    score, _, _, fn = symbolic_ansatz(parameters)
    rng = np.random.default_rng(SEED)
    n = 100000
    s = rng.uniform(-3.5, 3.5, n)
    r = rng.uniform(0.0, 8.0, n)
    rho = r**2
    u = (s**2 - 1.0) ** 2 + 0.3 * rho - 0.2
    keep = u > 2.0e-3
    s, r, rho, u = s[keep], r[keep], rho[keep], u[keep]
    q, residual, qs = fn(s, rho)

    # Near-boundary values at fixed energy-normal offsets; boundary s values
    # range from sqrt(1-sqrt(.2)) to sqrt(1+sqrt(.2)).
    s_boundary = np.linspace(np.sqrt(1 - np.sqrt(0.2)) + 1.0e-5, np.sqrt(1 + np.sqrt(0.2)) - 1.0e-5, 200)
    eps = 1.0e-8
    rho_boundary = (0.2 + eps - (s_boundary**2 - 1.0) ** 2) / 0.3
    q_b, _, _ = fn(s_boundary, rho_boundary)
    q_a, _, _ = fn(-s_boundary, rho_boundary)

    # Prediction sensitivity across the three fitting objectives in the same family.
    payload = json.loads((OUT / "reference_fit_results.json").read_text())
    from fit_reference import evaluate  # local reproducible model implementation

    family3 = [record for record in payload["all_fits"] if record["family"] == 3]
    predictions = {
        record["objective"]: evaluate(3, np.asarray(record["theta"]), s, r)[0]
        for record in family3
    }
    sensitivity = {}
    labels = sorted(predictions)
    for i, left in enumerate(labels):
        for right in labels[i + 1 :]:
            delta = predictions[left] - predictions[right]
            sensitivity[f"{left}_vs_{right}_rmse"] = float(np.sqrt(np.mean(delta**2)))

    reference = np.load(OUT / "reference_fine.npz")
    sref, rref = np.meshgrid(reference["s"], reference["r"], indexing="ij")
    uref = (sref**2 - 1.0) ** 2 + 0.3 * rref**2 - 0.2
    reference_mask = (uref > 0.002) & (np.abs(sref) <= 3.5) & (rref <= 8.0)
    q_reference_model = evaluate(3, np.asarray(selected["theta"]), sref[reference_mask], rref[reference_mask])[0]
    reference_error = q_reference_model - reference["q"][reference_mask]

    metrics = {
        "seed": SEED,
        "sample_count": int(s.size),
        "sample_region": "|s|<=3.5, 0<=r<=8, u>0.002",
        "parameters": parameters,
        "reference_rmse_full_grid": float(np.sqrt(np.mean(reference_error**2))),
        "reference_mae_full_grid": float(np.mean(np.abs(reference_error))),
        "reference_p95_full_grid": float(np.quantile(np.abs(reference_error), 0.95)),
        "raw_pde_rmse": float(np.sqrt(np.mean(residual**2))),
        "raw_pde_mae": float(np.mean(np.abs(residual))),
        "raw_pde_p95": float(np.quantile(np.abs(residual), 0.95)),
        "raw_pde_p99": float(np.quantile(np.abs(residual), 0.99)),
        "q_min": float(np.min(q)),
        "q_max": float(np.max(q)),
        "monotonicity_violation_fraction": float(np.mean(qs < -1.0e-9)),
        "boundary_eps": eps,
        "boundary_A_max_q": float(np.max(q_a)),
        "boundary_B_max_1_minus_q": float(np.max(1.0 - q_b)),
        "fit_objective_sensitivity": sensitivity,
        "score_expression": str(score),
    }
    (OUT / "final_validation.json").write_text(json.dumps(metrics, indent=2) + "\n")
    print(json.dumps(metrics, indent=2))

    # Continuous residual map, avoiding the excluded target interiors.
    sg = np.linspace(-3.5, 3.5, 501)
    rg = np.linspace(0.0, 8.0, 401)
    ss, rr = np.meshgrid(sg, rg, indexing="ij")
    uu = (ss**2 - 1.0) ** 2 + 0.3 * rr**2 - 0.2
    residual_grid = np.full_like(ss, np.nan)
    grid_mask = uu > 2.0e-3
    _, residual_grid[grid_mask], _ = fn(ss[grid_mask], rr[grid_mask] ** 2)
    limit = np.nanquantile(np.abs(residual_grid), 0.99)
    fig, ax = plt.subplots(figsize=(7.4, 4.8))
    image = ax.pcolormesh(sg, rg, residual_grid.T, shading="auto", cmap="RdBu_r", vmin=-limit, vmax=limit)
    ax.contour(sg, rg, (uu + 0.2).T, levels=[0.2], colors="black", linewidths=1.0)
    fig.colorbar(image, ax=ax, label=r"$Lq$")
    ax.set(
        xlabel=r"$s=x_1$",
        ylabel=r"$r=(\sum_{i=2}^{10}x_i^2)^{1/2}$",
        title="Continuous PDE residual of selected ansatz (color clipped at p99)",
        xlim=(-3.5, 3.5),
        ylim=(0, 8),
    )
    fig.tight_layout()
    fig.savefig(OUT / "pde_residual.png", dpi=180)
    plt.close(fig)

    q_model_grid = np.full_like(sref, np.nan)
    q_model_grid[reference_mask] = q_reference_model
    error_grid = q_model_grid - reference["q"]
    fig, axes = plt.subplots(1, 2, figsize=(12.0, 4.7), constrained_layout=True)
    levels = np.linspace(0.0, 1.0, 11)
    im0 = axes[0].contourf(reference["s"], reference["r"], q_model_grid.T, levels=levels, cmap="coolwarm")
    axes[0].contour(reference["s"], reference["r"], (uref + 0.2).T, levels=[0.2], colors="black")
    fig.colorbar(im0, ax=axes[0], label="ansatz q")
    error_limit = np.nanquantile(np.abs(error_grid), 0.99)
    im1 = axes[1].pcolormesh(
        reference["s"], reference["r"], error_grid.T,
        cmap="RdBu_r", vmin=-error_limit, vmax=error_limit, shading="auto",
    )
    fig.colorbar(im1, ax=axes[1], label="ansatz - reference")
    parameter_text = ", ".join(f"{key}={value:.4g}" for key, value in parameters.items())
    formula = r"$q=\sigma[\eta(s)\log(1+E/u)+(a_1s+a_3s^3)/((1+a_2s^2)(1+b\rho)^p)]$"
    for ax in axes:
        ax.set(
            xlabel=r"$s=x_1$",
            ylabel=r"$r=(\sum_{i=2}^{10}x_i^2)^{1/2}$",
            xlim=(-3.5, 3.5),
            ylim=(0.0, 8.0),
        )
    axes[0].set_title("Selected symbolic ansatz")
    axes[1].set_title("Error against fine reduced-PDE reference")
    fig.suptitle(formula + "\n" + parameter_text, fontsize=9.5)
    fig.savefig(OUT / "ansatz_diagnostics.png", dpi=180)
    plt.close(fig)


if __name__ == "__main__":
    main()
