"""Generate final plots and grid-refinement diagnostics for the selected ansatz."""

from __future__ import annotations

import csv
import json
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from scipy.interpolate import RegularGridInterpolator

import analyze_ansatz as aa
import test_physics_features as pf

OUT = Path(__file__).resolve().parent
SELECTED = "quartic_plus_potential_and_rugged_correctors"


def main() -> None:
    stored = json.loads((OUT / "physics_feature_parameters.json").read_text())
    par = stored["parameters"][SELECTED]
    log_c = float(par["log_c"])
    coef = np.asarray(par["coefficients"])
    mode_list = [tuple(x) for x in par["modes"]]
    physical_count = int(par["physical_count"])

    old = np.load(OUT / "reference_solution.npz")
    old_s, old_u, old_q = old["s"], old["u"], old["q"]
    ss, uu, qref, free = aa.solve_reference(321, save=False)
    da, db = aa.squared_distances(ss, uu)
    usable = free & (da > 0.015) & (db > 0.015)
    pred = np.full_like(qref, np.nan)
    pred[usable] = pf.predict(
        ss[usable], uu[usable], log_c, coef, mode_list, physical_count
    )
    error = pred - qref
    abs_error = np.abs(error[usable])

    interpolator = RegularGridInterpolator((old_s, old_u), old_q)
    coarse_interp = interpolator(np.column_stack([ss[usable], uu[usable]]))
    grid_difference = coarse_interp - qref[usable]

    rng = np.random.default_rng(20261021)
    cs = rng.uniform(aa.S0 + 0.025, aa.S1 - 0.025, 20000)
    cu = rng.uniform(aa.U0 + 0.025, aa.U1 - 0.025, 20000)
    cda, cdb = aa.squared_distances(cs, cu)
    keep = (cda > 0.04) & (cdb > 0.04)
    pde = pf.pde_residual(cs[keep], cu[keep], log_c, coef, mode_list, physical_count)
    random_q = pf.predict(cs[keep], cu[keep], log_c, coef, mode_list, physical_count)
    # Report a scale-aware strong residual in addition to the raw operator units.
    ps, pu = cs[keep], cu[keep]
    h = 5e-4
    args = (log_c, coef, mode_list, physical_count)
    q0 = pf.predict(ps, pu, *args)
    qsp, qsm = pf.predict(ps + h, pu, *args), pf.predict(ps - h, pu, *args)
    qup, qum = pf.predict(ps, pu + h, *args), pf.predict(ps, pu - h, *args)
    qs, qu = (qsp - qsm) / (2 * h), (qup - qum) / (2 * h)
    diffusion = aa.T * (qsp + qsm + qup + qum - 4 * q0) / h**2
    vs, vu = aa.grad_potential(ps, pu)
    drift = vs * qs + vu * qu
    relative_pde = np.sqrt(np.mean(pde**2)) / (
        np.sqrt(np.mean(diffusion**2)) + np.sqrt(np.mean(drift**2))
    )
    diagnostics = {
        "selected": SELECTED,
        "reference_grid": "321 x 321",
        "evaluation_points": int(np.count_nonzero(usable)),
        "rmse_vs_321_grid": float(np.sqrt(np.mean(error[usable] ** 2))),
        "mae_vs_321_grid": float(np.mean(abs_error)),
        "max_abs_vs_321_grid": float(np.max(abs_error)),
        "coarse_251_vs_321_rmse": float(np.sqrt(np.mean(grid_difference**2))),
        "pde_rms": float(np.sqrt(np.mean(pde**2))),
        "pde_median_abs": float(np.median(np.abs(pde))),
        "relative_pde_rms": float(relative_pde),
        "random_sample_min": float(np.min(random_q)),
        "random_sample_max": float(np.max(random_q)),
        "boundary_and_neumann": "exact analytically",
    }
    (OUT / "final_diagnostics.json").write_text(json.dumps(diagnostics, indent=2))

    flat_usable = np.flatnonzero(usable)
    worst_local = np.argsort(abs_error)[-20:][::-1]
    with (OUT / "worst_cases.csv").open("w", newline="") as handle:
        writer = csv.DictWriter(
            handle, fieldnames=["x1", "x2", "reference_q", "ansatz_q", "absolute_error"]
        )
        writer.writeheader()
        for local in worst_local:
            flat = flat_usable[local]
            i, j = np.unravel_index(flat, qref.shape)
            writer.writerow(
                {
                    "x1": ss[i, j],
                    "x2": uu[i, j],
                    "reference_q": qref[i, j],
                    "ansatz_q": pred[i, j],
                    "absolute_error": abs_error[local],
                }
            )

    masked_ref = np.where(usable, qref, np.nan)
    fig, axes = plt.subplots(1, 3, figsize=(14, 4.2), constrained_layout=True)
    for ax, values, title, cmap in zip(
        axes,
        (masked_ref, pred, error),
        ("321-grid reference", "selected ansatz", "ansatz - reference"),
        ("viridis", "viridis", "coolwarm"),
        strict=True,
    ):
        image = ax.pcolormesh(ss, uu, values, shading="auto", cmap=cmap)
        ax.set_aspect("equal")
        ax.set(xlabel="$x_1$", ylabel="$x_2$", title=title)
        fig.colorbar(image, ax=ax, shrink=0.84)
    fig.savefig(OUT / "field_and_residual_final.png", dpi=180)
    plt.close(fig)

    fig, (ax, text_ax) = plt.subplots(
        1, 2, figsize=(11.5, 5.7), gridspec_kw={"width_ratios": [1.05, 1]}, constrained_layout=True
    )
    ax.hexbin(qref[usable], pred[usable], gridsize=80, mincnt=1, bins="log", cmap="viridis")
    ax.plot([0, 1], [0, 1], "k--", lw=1)
    ax.set(xlabel="321-grid reference $q$", ylabel="ansatz $q$", xlim=(0, 1), ylim=(0, 1))
    ax.set_aspect("equal")
    b_text = ", ".join(
        f"b{m}{n}={value:.5g}"
        for (m, n), value in zip(mode_list, coef[: len(mode_list)], strict=True)
    )
    a_text = ", ".join(
        f"a{j + 1}={value:.5g}" for j, value in enumerate(coef[len(mode_list) :])
    )
    formula = (
        "$q=\\sigma(z)$\n"
        "$z=K\\log(d_A/d_B)+\\sum_{m+n\\leq4}b_{mn}\\cos(m\\xi)\\cos(n\\eta)$\n"
        f"$\\qquad+K\\sum_{{j=1}}^{{{physical_count}}}a_j\\phi_j$\n"
        f"$C={np.exp(log_c):.8g}$\n\n"
        f"{b_text}\n\n{a_text}"
    )
    text_ax.axis("off")
    text_ax.text(0.0, 1.0, formula, va="top", ha="left", fontsize=9, wrap=True)
    fig.savefig(OUT / "parity_plot_final.png", dpi=180)
    plt.close(fig)
    print(json.dumps(diagnostics, indent=2))


if __name__ == "__main__":
    main()
