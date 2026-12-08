"""Fit and compare boundary-exact committor ansatzes by PDE collocation.

All samples and optimizer starts are deterministic.  The reduced variables are
s=x_1 and r=sqrt(sum_{i=2}^{10} x_i**2); rotational symmetry converts the
10-dimensional PDE into a two-dimensional radial PDE.
"""

from __future__ import annotations

import csv
from dataclasses import dataclass
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import sympy as sp
from scipy.optimize import least_squares
from scipy.stats import qmc

T = 1.0 / 3.0
OUT = Path(__file__).resolve().parent


@dataclass
class Candidate:
    name: str
    parameter_names: tuple[str, ...]
    qfun: object
    residual_fun: object


def make_candidate(name: str) -> Candidate:
    s, r = sp.symbols("s r", real=True)
    z = (s**2 - 1) ** 2 + sp.Rational(3, 10) * r**2 - sp.Rational(1, 5)
    e = 3 * z  # beta * (V - 0.2), hence dimensionless
    fs = s**2 / (1 + s**2)
    fz = e / (1 + e)
    transverse_energy = sp.Rational(9, 10) * r**2
    fr = transverse_energy / (1 + transverse_energy)
    kernel = e

    if name == "iteration_1":
        pars = sp.symbols("h0", real=True)
        pars = (pars,)
        g = s
        log_h = pars[0]
    elif name == "iteration_2":
        pars = sp.symbols("h0 h1 h2 g1", real=True)
        g = s * sp.exp(pars[3] * fs)
        log_h = pars[0] + pars[1] * fz + pars[2] * fr
    elif name == "iteration_3":
        pars = sp.symbols("h0 h1 h2 p h3", real=True)
        # p>1 makes the drift residual decay as |s| -> infinity.
        g = s * (1 + s**2) ** pars[3]
        log_h = pars[0] + pars[1] * fz + pars[2] * fr + pars[4] * fz * fr
    elif name == "iteration_4":
        pars = sp.symbols("h0 h1 h2 p alpha", real=True)
        g = s * (1 + s**2) ** pars[3]
        log_h = pars[0] + pars[1] * fz + pars[2] * fr
        # Linear at the absorbing boundary, fitted algebraic decay at infinity.
        kernel = e * (1 + e) ** (pars[4] - 1)
    else:
        raise ValueError(name)

    h = sp.exp(log_h)
    q = (1 + g / sp.sqrt(g**2 + kernel * h)) / 2
    qs = sp.diff(q, s)
    qr = sp.diff(q, r)
    lap = sp.diff(qs, s) + sp.diff(qr, r) + 8 * qr / r
    residual = T * lap - 4 * s * (s**2 - 1) * qs - sp.Rational(3, 5) * r * qr
    args = (s, r, *pars)
    return Candidate(
        name=name,
        parameter_names=tuple(str(p) for p in pars),
        qfun=sp.lambdify(args, q, modules="numpy", cse=True),
        residual_fun=sp.lambdify(args, residual, modules="numpy", cse=True),
    )


def potential(s: np.ndarray, r: np.ndarray) -> np.ndarray:
    return (s**2 - 1) ** 2 + 0.3 * r**2


def collocation_points(seed: int, validation: bool = False) -> tuple[np.ndarray, np.ndarray]:
    """Mixture covering the transition tube, far field, axis, and boundary layer."""
    offset = 1000 if validation else 0
    n = 2048 if validation else 4096
    uv = qmc.Sobol(2, scramble=True, seed=seed + offset).random_base2(int(np.log2(n)))
    # Half broad box, half transition-focused box.
    broad_s = 0.004 + 2.996 * uv[: n // 2, 0]
    broad_r = 0.004 + 4.996 * uv[: n // 2, 1]
    focus_s = 0.004 + 1.596 * uv[n // 2 :, 0]
    focus_r = 0.004 + 1.996 * uv[n // 2 :, 1]
    s = np.concatenate((broad_s, focus_s))
    r = np.concatenate((broad_r, focus_r))

    # Add logarithmically distributed offsets from the B boundary.
    rng = np.random.default_rng(seed + offset + 17)
    nb = 900 if validation else 1800
    sb = rng.uniform(np.sqrt(1 - np.sqrt(0.2)), np.sqrt(1 + np.sqrt(0.2)), nb)
    u = (sb**2 - 1) ** 2
    delta = 10 ** rng.uniform(-3.5, -0.15, nb)
    rb = np.sqrt(np.maximum((0.2 - u + delta) / 0.3, 1e-8))
    s = np.concatenate((s, sb))
    r = np.concatenate((r, rb))

    # The open domain excludes the well interior.
    keep = potential(s, r) > 0.200001
    return s[keep], r[keep]


def local_scale(s: np.ndarray, r: np.ndarray) -> np.ndarray:
    """A dimensionless local operator scale for the scaled-residual fit."""
    return 1.0 + np.abs(4 * s * (s**2 - 1)) + 0.6 * r


def fit_candidate(
    cand: Candidate,
    s: np.ndarray,
    r: np.ndarray,
    objective: str,
    start: np.ndarray,
) -> np.ndarray:
    scale = local_scale(s, r)

    def fun(theta: np.ndarray) -> np.ndarray:
        raw = np.asarray(cand.residual_fun(s, r, *theta), dtype=float)
        if objective == "raw":
            data = raw
        elif objective == "scaled":
            data = raw / scale
        elif objective == "robust":
            # least_squares applies the robust loss; retain raw physical units.
            data = raw
        else:
            raise ValueError(objective)
        # A weak prior avoids needlessly extreme bounded-feature coefficients.
        return np.concatenate((data, 0.01 * theta))

    kwargs = {"loss": "soft_l1", "f_scale": 0.1} if objective == "robust" else {}
    lower = np.full(len(start), -8.0)
    upper = np.full(len(start), 8.0)
    if "p" in cand.parameter_names:
        lower[cand.parameter_names.index("p")] = 1.001
        upper[cand.parameter_names.index("p")] = 4.0
    if "alpha" in cand.parameter_names:
        lower[cand.parameter_names.index("alpha")] = 0.02
        upper[cand.parameter_names.index("alpha")] = 2.0
    result = least_squares(
        fun,
        start,
        bounds=(lower, upper),
        max_nfev=350,
        xtol=2e-10,
        ftol=2e-10,
        gtol=2e-10,
        **kwargs,
    )
    if not result.success:
        raise RuntimeError(f"{cand.name}/{objective}: {result.message}")
    return result.x


def metrics(cand: Candidate, theta: np.ndarray, s: np.ndarray, r: np.ndarray) -> dict[str, float]:
    res = np.asarray(cand.residual_fun(s, r, *theta), dtype=float)
    q = np.asarray(cand.qfun(s, r, *theta), dtype=float)
    return {
        "rmse_residual": float(np.sqrt(np.mean(res**2))),
        "scaled_rmse_residual": float(np.sqrt(np.mean((res / local_scale(s, r)) ** 2))),
        "mae_residual": float(np.mean(np.abs(res))),
        "p95_abs_residual": float(np.quantile(np.abs(res), 0.95)),
        "max_abs_residual": float(np.max(np.abs(res))),
        "min_q": float(np.min(q)),
        "max_q": float(np.max(q)),
    }


def boundary_errors(cand: Candidate, theta: np.ndarray) -> tuple[float, float]:
    sb = np.linspace(np.sqrt(1 - np.sqrt(0.2)), np.sqrt(1 + np.sqrt(0.2)), 301)
    rb = np.sqrt(np.maximum((0.2 - (sb**2 - 1) ** 2) / 0.3, 0.0))
    qb = np.asarray(cand.qfun(sb, rb, *theta), dtype=float)
    qa = np.asarray(cand.qfun(-sb, rb, *theta), dtype=float)
    return float(np.max(np.abs(qa))), float(np.max(np.abs(qb - 1)))


def main() -> None:
    train_s, train_r = collocation_points(seed=20261018)
    valid_s, valid_r = collocation_points(seed=20261018, validation=True)
    rows: list[dict[str, object]] = []
    fitted: dict[str, tuple[Candidate, np.ndarray]] = {}

    for name in ("iteration_1", "iteration_2", "iteration_3", "iteration_4"):
        cand = make_candidate(name)
        starts = np.zeros(len(cand.parameter_names))
        if "p" in cand.parameter_names:
            starts[cand.parameter_names.index("p")] = 1.3
        if "alpha" in cand.parameter_names:
            starts[cand.parameter_names.index("alpha")] = 0.3
        objective_fits: dict[str, np.ndarray] = {}
        for objective in ("raw", "scaled", "robust"):
            theta = fit_candidate(cand, train_s, train_r, objective, starts)
            objective_fits[objective] = theta
            result = metrics(cand, theta, valid_s, valid_r)
            aerr, berr = boundary_errors(cand, theta)
            rows.append(
                {
                    "candidate": name,
                    "objective": objective,
                    "parameters": ";".join(f"{x:.10g}" for x in theta),
                    **result,
                    "A_boundary_max_error": aerr,
                    "B_boundary_max_error": berr,
                }
            )
        # Select by validation raw RMSE, the direct physical PDE criterion.
        best_obj = min(
            objective_fits,
            key=lambda obj: metrics(cand, objective_fits[obj], valid_s, valid_r)["rmse_residual"],
        )
        fitted[name] = (cand, objective_fits[best_obj])

    with (OUT / "fit_metrics.csv").open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)

    # Residual ECDF exposes tails that a single RMSE can conceal.
    fig, ax = plt.subplots(figsize=(7.2, 4.8))
    for name, (cand, theta) in fitted.items():
        values = np.sort(np.abs(cand.residual_fun(valid_s, valid_r, *theta)))
        y = np.arange(1, len(values) + 1) / len(values)
        ax.semilogx(np.maximum(values, 1e-12), y, label=name.replace("_", " "))
    ax.set(xlabel=r"absolute PDE residual $|Lq|$", ylabel="empirical cumulative fraction")
    ax.grid(alpha=0.25)
    ax.legend()
    fig.tight_layout()
    fig.savefig(OUT / "residual_ecdf.png", dpi=180)
    plt.close(fig)

    # Plot the final surface over the dynamically relevant region and obstacle.
    cand, theta = fitted["iteration_4"]
    sg = np.linspace(-2.0, 2.0, 401)
    rg = np.linspace(0.002, 2.5, 301)
    ss, rr = np.meshgrid(sg, rg)
    zz = potential(ss, rr)
    qq = cand.qfun(ss, rr, *theta)
    qq = np.where(zz <= 0.2, np.where(ss < 0, 0.0, 1.0), qq)
    fig, ax = plt.subplots(figsize=(7.4, 4.8))
    levels = np.linspace(0, 1, 21)
    contour = ax.contourf(ss, rr, qq, levels=levels, cmap="coolwarm")
    ax.contour(ss, rr, zz, levels=[0.2], colors="black", linewidths=1.4)
    fig.colorbar(contour, ax=ax, label=r"$q(s,r)$")
    ax.set(xlabel=r"$s=x_1$", ylabel=r"$r=(\sum_{i=2}^{10}x_i^2)^{1/2}$")
    ax.set_title("Selected iteration 4 boundary-exact ansatz")
    fig.tight_layout()
    fig.savefig(OUT / "final_ansatz_surface.png", dpi=180)
    plt.close(fig)

    # Dense pointwise audit and worst cases for the selected expression.
    audit_s = np.linspace(-3.0, 3.0, 601)
    audit_r = np.linspace(0.003, 5.0, 401)
    ass, arr = np.meshgrid(audit_s, audit_r)
    exterior = potential(ass, arr) > 0.20001
    audit_residual = np.full_like(ass, np.nan)
    audit_q = np.full_like(ass, np.nan)
    audit_residual[exterior] = cand.residual_fun(ass[exterior], arr[exterior], *theta)
    audit_q[exterior] = cand.qfun(ass[exterior], arr[exterior], *theta)
    flat_indices = np.flatnonzero(exterior)
    order = np.argsort(np.abs(audit_residual.ravel()[flat_indices]))[::-1][:25]
    worst = flat_indices[order]
    with (OUT / "worst_cases.csv").open("w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle)
        writer.writerow(("s", "r", "V", "q", "PDE_residual"))
        for index in worst:
            i, j = np.unravel_index(index, ass.shape)
            writer.writerow(
                (ass[i, j], arr[i, j], potential(ass[i, j], arr[i, j]), audit_q[i, j], audit_residual[i, j])
            )

    fig, ax = plt.subplots(figsize=(7.4, 4.8))
    log_residual = np.log10(np.maximum(np.abs(audit_residual), 1e-8))
    image = ax.pcolormesh(ass, arr, log_residual, shading="auto", cmap="magma", vmin=-4, vmax=0)
    ax.contour(ass, arr, potential(ass, arr), levels=[0.2], colors="cyan", linewidths=1.2)
    fig.colorbar(image, ax=ax, label=r"$\log_{10}|Lq|$")
    ax.set(xlabel=r"$s=x_1$", ylabel=r"$r=(\sum_{i=2}^{10}x_i^2)^{1/2}$")
    ax.set_title("Selected ansatz PDE-residual audit")
    fig.tight_layout()
    fig.savefig(OUT / "residual_map.png", dpi=180)
    plt.close(fig)

    # Save exact chosen parameters in a small, machine-readable table.
    with (OUT / "selected_parameters.csv").open("w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle)
        writer.writerow(("candidate", "parameter", "value"))
        for name, (cand, theta) in fitted.items():
            for pname, value in zip(cand.parameter_names, theta, strict=True):
                writer.writerow((name, pname, f"{value:.16g}"))

    # Audit the positive-x1 tail where the bounded-g iteration has the wrong limit.
    tail_s = np.geomspace(1.25, 100.0, 240)
    tail_r = np.full_like(tail_s, 0.1)
    with (OUT / "far_field.csv").open("w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle)
        writer.writerow(("candidate", "s", "r", "q", "PDE_residual"))
        for name in ("iteration_2", "iteration_4"):
            cand, theta = fitted[name]
            qvals = cand.qfun(tail_s, tail_r, *theta)
            residuals = cand.residual_fun(tail_s, tail_r, *theta)
            for sv, rv, qv, lv in zip(tail_s, tail_r, qvals, residuals, strict=True):
                writer.writerow((name, sv, rv, qv, lv))

    fig, axes = plt.subplots(1, 2, figsize=(9.0, 3.8))
    for name in ("iteration_2", "iteration_4"):
        cand, theta = fitted[name]
        label = name.replace("_", " ")
        axes[0].semilogx(tail_s, cand.qfun(tail_s, tail_r, *theta), label=label)
        axes[1].loglog(
            tail_s,
            np.maximum(np.abs(cand.residual_fun(tail_s, tail_r, *theta)), 1e-14),
            label=label,
        )
    axes[0].set(xlabel=r"$x_1$", ylabel=r"$q(x_1,0.1)$", ylim=(0.45, 1.02))
    axes[1].set(xlabel=r"$x_1$", ylabel=r"$|Lq|(x_1,0.1)$")
    for ax in axes:
        ax.grid(alpha=0.25)
        ax.legend()
    fig.tight_layout()
    fig.savefig(OUT / "far_field_audit.png", dpi=180)
    plt.close(fig)


if __name__ == "__main__":
    main()
