"""Iteration 3: PDE-aware refinement, robustness, and hard-constraint audit."""

import json

import matplotlib.pyplot as plt
import numpy as np
from scipy.optimize import least_squares

from common import (
    CA,
    CB,
    LIMS,
    RHO,
    ansatz,
    design,
    geometric_factors,
    grad_potential,
    metrics,
    monomial_powers,
    pde_residual,
)
from iteration2 import fit_direct, initial_logodds


def collocation_points() -> tuple[np.ndarray, np.ndarray]:
    s1 = np.linspace(LIMS[0] + 0.015, LIMS[1] - 0.015, 92)
    t1 = np.linspace(LIMS[2] + 0.015, LIMS[3] - 0.015, 92)
    s, t = np.meshgrid(s1, t1, indexing="ij")
    da = np.sqrt((s - CA[0]) ** 2 + (t - CA[1]) ** 2) - RHO
    db = np.sqrt((s - CB[0]) ** 2 + (t - CB[1]) ** 2) - RHO
    keep = (da > 0.02) & (db > 0.02)
    return s[keep], t[keep]


def scaled_pde(s: np.ndarray, t: np.ndarray, coeff: np.ndarray, degree: int) -> np.ndarray:
    raw, _ = pde_residual(s, t, coeff, degree)
    vs, vt = grad_potential(s, t)
    return raw / (40.0 + np.abs(vs) + np.abs(vt))


def summarize_pde(s: np.ndarray, t: np.ndarray, coeff: np.ndarray, degree: int) -> dict[str, float]:
    val = scaled_pde(s, t, coeff, degree)
    return {
        "pde_scaled_rms": float(np.sqrt(np.mean(val**2))),
        "pde_scaled_median_abs": float(np.median(np.abs(val))),
        "pde_scaled_p95_abs": float(np.quantile(np.abs(val), 0.95)),
        "pde_scaled_max_abs": float(np.max(np.abs(val))),
    }


def constraint_audit(coeff: np.ndarray, degree: int) -> dict[str, float]:
    angle = np.linspace(0.0, 2.0 * np.pi, 721)
    sa, ta = CA[0] + RHO * np.cos(angle), CA[1] + RHO * np.sin(angle)
    sb, tb = CB[0] + RHO * np.cos(angle), CB[1] + RHO * np.sin(angle)
    # Use the algebraic factors directly because floating log evaluation at pa=0 is clipped.
    paa, pba = geometric_factors(sa, ta)
    pab, pbb = geometric_factors(sb, tb)
    fa, fb = design(sa, ta, degree) @ coeff, design(sb, tb, degree) @ coeff
    qa = paa * np.exp(fa) / (paa * np.exp(fa) + pba)
    qb = pab * np.exp(fb) / (pab * np.exp(fb) + pbb)

    h = 1e-5
    edge_sets = [
        (np.full(501, LIMS[0]), np.linspace(LIMS[2], LIMS[3], 501), "s"),
        (np.full(501, LIMS[1]), np.linspace(LIMS[2], LIMS[3], 501), "s"),
        (np.linspace(LIMS[0], LIMS[1], 501), np.full(501, LIMS[2]), "t"),
        (np.linspace(LIMS[0], LIMS[1], 501), np.full(501, LIMS[3]), "t"),
    ]
    derivs = []
    for s, t, axis in edge_sets:
        if axis == "s":
            derivs.append((ansatz(s + h, t, coeff, degree) - ansatz(s - h, t, coeff, degree)) / (2 * h))
        else:
            derivs.append((ansatz(s, t + h, coeff, degree) - ansatz(s, t - h, coeff, degree)) / (2 * h))
    return {
        "A_boundary_max_abs_q": float(np.nanmax(np.abs(qa))),
        "B_boundary_max_abs_1_minus_q": float(np.nanmax(np.abs(1.0 - qb))),
        "outer_normal_derivative_max_abs": float(max(np.max(np.abs(item)) for item in derivs)),
    }


def main() -> None:
    data = np.load("reference.npz")
    active = data["active"]
    s, t, q = data["s"][active], data["t"][active], data["q"][active]
    ii, jj = np.nonzero(active)
    fitpick = (3 * ii + jj) % 3 == 0
    sc, tc = collocation_points()
    reports = {}
    candidates = {}
    for degree in (4, 5):
        init = initial_logodds(s[fitpick], t[fitpick], q[fitpick], degree)
        direct = fit_direct(s[fitpick], t[fitpick], q[fitpick], degree, init, "linear")
        candidates[f"degree_{degree}_direct"] = direct
        reports[f"degree_{degree}_direct"] = metrics(ansatz(s, t, direct, degree), q)
        reports[f"degree_{degree}_direct"].update(summarize_pde(sc, tc, direct, degree))

        # A hybrid fit balances reference accuracy with the differential equation.
        # Subsample the anchors so neither residual block dominates merely by its size.
        anchor = np.arange(s.size) % 6 == 0
        def objective(
            c: np.ndarray, anchor: np.ndarray = anchor, degree: int = degree
        ) -> np.ndarray:
            data_error = ansatz(s[anchor], t[anchor], c, degree) - q[anchor]
            return np.concatenate((data_error, 0.04 * scaled_pde(sc, tc, c, degree)))

        hybrid_fit = least_squares(
            objective,
            direct,
            loss="soft_l1",
            f_scale=0.03,
            max_nfev=160,
            xtol=2e-10,
            ftol=2e-10,
            gtol=2e-10,
        )
        if not hybrid_fit.success:
            raise RuntimeError(hybrid_fit.message)
        hybrid = hybrid_fit.x
        candidates[f"degree_{degree}_hybrid"] = hybrid
        reports[f"degree_{degree}_hybrid"] = metrics(ansatz(s, t, hybrid, degree), q)
        reports[f"degree_{degree}_hybrid"].update(summarize_pde(sc, tc, hybrid, degree))

    # Degree four is retained as the compact choice; select direct or hybrid by
    # a transparent compromise score (one reference RMSE plus 0.04 PDE RMS).
    choices = ("degree_4_direct", "degree_4_hybrid")
    selected_name = min(choices, key=lambda key: reports[key]["rmse"] + 0.04 * reports[key]["pde_scaled_rms"])
    selected = candidates[selected_name]
    reports[selected_name].update(constraint_audit(selected, 4))
    output = {
        "selected": selected_name,
        "powers": monomial_powers(4),
        "coefficients": selected.tolist(),
        "models": reports,
    }
    with open("iteration3_results.json", "w", encoding="utf-8") as handle:
        json.dump(output, handle, indent=2)
    np.save("final_coefficients.npy", selected)

    pred = ansatz(s, t, selected, 4)
    fig, axes = plt.subplots(1, 2, figsize=(10, 4.4), constrained_layout=True)
    axes[0].scatter(q[::7], pred[::7], s=3, alpha=0.25)
    axes[0].plot([0, 1], [0, 1], "k--", lw=1)
    formula = "$q=p_Ae^{P_4}/(p_Ae^{P_4}+p_B)$\n" + "15 fitted coefficients"
    axes[0].text(0.03, 0.97, formula, transform=axes[0].transAxes, va="top", fontsize=9)
    axes[0].set(xlabel="finite-volume reference", ylabel="ansatz", title="Parity plot")
    residual = pred - q
    axes[1].scatter(q[::7], residual[::7], s=3, alpha=0.25)
    axes[1].axhline(0.0, color="k", ls="--", lw=1)
    axes[1].set(xlabel="finite-volume reference", ylabel="ansatz - reference", title="Residuals")
    fig.savefig("iteration3_parity_residuals.png", dpi=180)
    plt.close(fig)
    print(json.dumps(output, indent=2))


if __name__ == "__main__":
    main()
