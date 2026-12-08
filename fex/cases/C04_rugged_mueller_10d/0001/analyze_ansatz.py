"""Fit and diagnose constrained symbolic ansatzes for the rugged Mueller committor.

The reference calculation is a conservative finite-volume/finite-difference solve of
div(exp(-V/T) grad(q)) = 0 on a Cartesian grid.  All randomness is deterministic.
"""

from __future__ import annotations

import csv
import json
from dataclasses import asdict, dataclass
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from numpy.typing import NDArray
from scipy.optimize import least_squares, minimize_scalar
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import spsolve

OUT = Path(__file__).resolve().parent
T = 40.0
S0, S1 = -1.5, 1.0
U0, U1 = -0.5, 2.0
LS, LU = S1 - S0, U1 - U0
RADIUS = 0.3
CA = np.array([-0.57, 1.43])
CB = np.array([0.56, 0.044])


def potential(s: NDArray, u: NDArray) -> NDArray:
    """Two-dimensional rugged Mueller potential."""
    aa = np.array([-1.0, -1.0, -6.5, 0.7])
    bb = np.array([0.0, 0.0, 11.0, 0.6])
    cc = np.array([-10.0, -10.0, -6.5, 0.7])
    dd = np.array([-200.0, -100.0, -170.0, 15.0])
    xx = np.array([1.0, 0.0, -0.5, -1.0])
    yy = np.array([0.0, 0.5, 1.5, 1.0])
    out = np.zeros(np.broadcast_shapes(s.shape, u.shape))
    for a, b, c, d, x, y in zip(aa, bb, cc, dd, xx, yy, strict=True):
        ds, du = s - x, u - y
        out += d * np.exp(a * ds**2 + b * ds * du + c * du**2)
    return out + 9.0 * np.sin(10.0 * np.pi * s) * np.sin(10.0 * np.pi * u)


def grad_potential(s: NDArray, u: NDArray) -> tuple[NDArray, NDArray]:
    aa = np.array([-1.0, -1.0, -6.5, 0.7])
    bb = np.array([0.0, 0.0, 11.0, 0.6])
    cc = np.array([-10.0, -10.0, -6.5, 0.7])
    dd = np.array([-200.0, -100.0, -170.0, 15.0])
    xx = np.array([1.0, 0.0, -0.5, -1.0])
    yy = np.array([0.0, 0.5, 1.5, 1.0])
    vs = np.zeros(np.broadcast_shapes(s.shape, u.shape))
    vu = np.zeros_like(vs)
    for a, b, c, d, x, y in zip(aa, bb, cc, dd, xx, yy, strict=True):
        ds, du = s - x, u - y
        term = d * np.exp(a * ds**2 + b * ds * du + c * du**2)
        vs += term * (2.0 * a * ds + b * du)
        vu += term * (b * ds + 2.0 * c * du)
    vs += 90.0 * np.pi * np.cos(10.0 * np.pi * s) * np.sin(10.0 * np.pi * u)
    vu += 90.0 * np.pi * np.sin(10.0 * np.pi * s) * np.cos(10.0 * np.pi * u)
    return vs, vu


def squared_distances(s: NDArray, u: NDArray) -> tuple[NDArray, NDArray]:
    da = (s - CA[0]) ** 2 + (u - CA[1]) ** 2 - RADIUS**2
    db = (s - CB[0]) ** 2 + (u - CB[1]) ** 2 - RADIUS**2
    return da, db


def solve_reference(
    n: int = 251, *, save: bool = True
) -> tuple[NDArray, NDArray, NDArray, NDArray]:
    """Solve the divergence-form equation with no-flux outer faces."""
    s = np.linspace(S0, S1, n)
    u = np.linspace(U0, U1, n)
    ss, uu = np.meshgrid(s, u, indexing="ij")
    da, db = squared_distances(ss, uu)
    in_a, in_b = da <= 0.0, db <= 0.0
    free = ~(in_a | in_b)
    idx = -np.ones((n, n), dtype=int)
    idx[free] = np.arange(np.count_nonzero(free))
    # Shift log-weights by a constant to improve conditioning without changing q.
    logw = -potential(ss, uu) / T
    logw -= np.max(logw)
    w = np.exp(logw)
    rows: list[int] = []
    cols: list[int] = []
    vals: list[float] = []
    rhs = np.zeros(np.count_nonzero(free))
    for i, j in np.argwhere(free):
        row = idx[i, j]
        diagonal = 0.0
        for ni, nj in ((i - 1, j), (i + 1, j), (i, j - 1), (i, j + 1)):
            if ni < 0 or ni >= n or nj < 0 or nj >= n:
                continue  # reflecting/no-flux outer face
            # Geometric mean is the midpoint value for linearly interpolated log w.
            conductance = float(np.sqrt(w[i, j] * w[ni, nj]))
            diagonal += conductance
            if free[ni, nj]:
                rows.append(row)
                cols.append(int(idx[ni, nj]))
                vals.append(-conductance)
            elif in_b[ni, nj]:
                rhs[row] += conductance
        rows.append(row)
        cols.append(row)
        vals.append(diagonal)
    matrix = coo_matrix((vals, (rows, cols)), shape=(rhs.size, rhs.size)).tocsr()
    q = np.empty((n, n))
    q[in_a] = 0.0
    q[in_b] = 1.0
    q[free] = spsolve(matrix, rhs)
    if save:
        np.savez_compressed(OUT / "reference_solution.npz", s=s, u=u, q=q, free=free)
    return ss, uu, q, free


def modes(total_degree: int) -> list[tuple[int, int]]:
    return [(m, n) for m in range(total_degree + 1) for n in range(total_degree + 1 - m)]


def features(s: NDArray, u: NDArray, mode_list: list[tuple[int, int]]) -> NDArray:
    xs = np.pi * (s - S0) / LS
    xu = np.pi * (u - U0) / LU
    return np.column_stack([np.cos(m * xs) * np.cos(n * xu) for m, n in mode_list])


def gate_and_logratio(s: NDArray, u: NDArray, log_c: float) -> tuple[NDArray, NDArray]:
    da, db = squared_distances(s, u)
    if np.any(da <= 0.0) or np.any(db <= 0.0):
        raise ValueError("ansatz is evaluated only in the open domain")
    edge = ((s - S0) * (S1 - s) * (u - U0) * (U1 - u)) ** 2
    rterm = np.exp(log_c) * edge
    product2 = (da * db) ** 2
    gate = rterm / (rterm + product2)
    return gate, np.log(da / db)


def expit_stable(z: NDArray) -> NDArray:
    out = np.empty_like(z)
    positive = z >= 0.0
    out[positive] = 1.0 / (1.0 + np.exp(-z[positive]))
    ez = np.exp(z[~positive])
    out[~positive] = ez / (1.0 + ez)
    return out


def predict(
    s: NDArray,
    u: NDArray,
    log_c: float,
    coef: NDArray,
    mode_list: list[tuple[int, int]],
) -> NDArray:
    gate, logratio = gate_and_logratio(s, u, log_c)
    z = gate * logratio + features(s, u, mode_list) @ coef
    return expit_stable(z)


def initial_logit_fit(
    s: NDArray,
    u: NDArray,
    q: NDArray,
    mode_list: list[tuple[int, int]],
    log_c: float,
) -> NDArray:
    gate, logratio = gate_and_logratio(s, u, log_c)
    target = np.log(np.clip(q, 1e-5, 1 - 1e-5) / np.clip(1 - q, 1e-5, 1 - 1e-5))
    return np.linalg.lstsq(features(s, u, mode_list), target - gate * logratio, rcond=None)[0]


def fit_direct(
    s: NDArray,
    u: NDArray,
    q: NDArray,
    mode_list: list[tuple[int, int]],
    robust: bool,
) -> tuple[float, NDArray]:
    """Fit q directly, with logit regression used only for initialization."""
    # First profile over the nonlinear gate scale using fast logit regressions.
    def profile(log_c: float) -> float:
        coef = initial_logit_fit(s, u, q, mode_list, log_c)
        residual = predict(s, u, log_c, coef, mode_list) - q
        return float(np.mean(residual**2))

    scalar = minimize_scalar(profile, bounds=(-8.0, 12.0), method="bounded")
    x0 = np.r_[scalar.x, initial_logit_fit(s, u, q, mode_list, scalar.x)]

    def residual(par: NDArray) -> NDArray:
        return predict(s, u, par[0], par[1:], mode_list) - q

    result = least_squares(
        residual,
        x0,
        loss="soft_l1" if robust else "linear",
        f_scale=0.01,
        max_nfev=120,
        verbose=0,
    )
    return float(result.x[0]), result.x[1:]


@dataclass
class Metrics:
    candidate: str
    formulation: str
    degree: int
    parameters: int
    c: float
    train_rmse: float
    validation_rmse: float
    validation_mae: float
    validation_max_abs: float
    pde_rms: float
    pde_median_abs: float
    outer_neumann_max: float
    boundary_limit_max: float
    sampled_min: float
    sampled_max: float


def pde_residual(
    s: NDArray,
    u: NDArray,
    log_c: float,
    coef: NDArray,
    mode_list: list[tuple[int, int]],
    h: float = 5e-4,
) -> NDArray:
    q0 = predict(s, u, log_c, coef, mode_list)
    qsp = predict(s + h, u, log_c, coef, mode_list)
    qsm = predict(s - h, u, log_c, coef, mode_list)
    qup = predict(s, u + h, log_c, coef, mode_list)
    qum = predict(s, u - h, log_c, coef, mode_list)
    qs = (qsp - qsm) / (2.0 * h)
    qu = (qup - qum) / (2.0 * h)
    lap = (qsp + qsm + qup + qum - 4.0 * q0) / h**2
    vs, vu = grad_potential(s, u)
    return T * lap - vs * qs - vu * qu


def boundary_diagnostics(
    log_c: float, coef: NDArray, mode_list: list[tuple[int, int]]
) -> tuple[float, float]:
    theta = np.linspace(0.0, 2.0 * np.pi, 401, endpoint=False)
    eps = 1e-8
    qa = predict(
        CA[0] + (RADIUS + eps) * np.cos(theta),
        CA[1] + (RADIUS + eps) * np.sin(theta),
        log_c,
        coef,
        mode_list,
    )
    qb = predict(
        CB[0] + (RADIUS + eps) * np.cos(theta),
        CB[1] + (RADIUS + eps) * np.sin(theta),
        log_c,
        coef,
        mode_list,
    )
    boundary_error = float(max(np.max(qa), np.max(1.0 - qb)))
    # First-order difference at each edge; exact derivative is zero analytically.
    h = 1e-5
    line_s = np.linspace(S0 + 0.01, S1 - 0.01, 401)
    line_u = np.linspace(U0 + 0.01, U1 - 0.01, 401)
    derivatives = [
        (predict(np.full_like(line_u, S0 + h), line_u, log_c, coef, mode_list)
         - predict(np.full_like(line_u, S0), line_u, log_c, coef, mode_list)) / h,
        (predict(np.full_like(line_u, S1), line_u, log_c, coef, mode_list)
         - predict(np.full_like(line_u, S1 - h), line_u, log_c, coef, mode_list)) / h,
        (predict(line_s, np.full_like(line_s, U0 + h), log_c, coef, mode_list)
         - predict(line_s, np.full_like(line_s, U0), log_c, coef, mode_list)) / h,
        (predict(line_s, np.full_like(line_s, U1), log_c, coef, mode_list)
         - predict(line_s, np.full_like(line_s, U1 - h), log_c, coef, mode_list)) / h,
    ]
    return boundary_error, float(max(np.max(np.abs(x)) for x in derivatives))


def evaluate_candidate(
    name: str,
    formulation: str,
    degree: int,
    log_c: float,
    coef: NDArray,
    mode_list: list[tuple[int, int]],
    train: tuple[NDArray, NDArray, NDArray],
    valid: tuple[NDArray, NDArray, NDArray],
    rng: np.random.Generator,
) -> Metrics:
    st, ut, qt = train
    sv, uv, qv = valid
    train_error = predict(st, ut, log_c, coef, mode_list) - qt
    valid_prediction = predict(sv, uv, log_c, coef, mode_list)
    valid_error = valid_prediction - qv
    # Interior collocation points for a strong-form diagnostic.
    pc_s = rng.uniform(S0 + 0.02, S1 - 0.02, 12000)
    pc_u = rng.uniform(U0 + 0.02, U1 - 0.02, 12000)
    da, db = squared_distances(pc_s, pc_u)
    keep = (da > 0.03) & (db > 0.03)
    residual = pde_residual(pc_s[keep], pc_u[keep], log_c, coef, mode_list)
    boundary_error, outer_error = boundary_diagnostics(log_c, coef, mode_list)
    random_pred = predict(pc_s[keep], pc_u[keep], log_c, coef, mode_list)
    return Metrics(
        candidate=name,
        formulation=formulation,
        degree=degree,
        parameters=1 + len(coef),
        c=float(np.exp(log_c)),
        train_rmse=float(np.sqrt(np.mean(train_error**2))),
        validation_rmse=float(np.sqrt(np.mean(valid_error**2))),
        validation_mae=float(np.mean(np.abs(valid_error))),
        validation_max_abs=float(np.max(np.abs(valid_error))),
        pde_rms=float(np.sqrt(np.mean(residual**2))),
        pde_median_abs=float(np.median(np.abs(residual))),
        outer_neumann_max=outer_error,
        boundary_limit_max=boundary_error,
        sampled_min=float(np.min(random_pred)),
        sampled_max=float(np.max(random_pred)),
    )


def save_plots(
    ss: NDArray,
    uu: NDArray,
    qref: NDArray,
    free: NDArray,
    log_c: float,
    coef: NDArray,
    mode_list: list[tuple[int, int]],
) -> None:
    qfit = np.full_like(qref, np.nan)
    qfit[free] = predict(ss[free], uu[free], log_c, coef, mode_list)
    err = qfit - qref
    fig, axes = plt.subplots(1, 3, figsize=(14, 4.2), constrained_layout=True)
    for ax, values, title, cmap in zip(
        axes,
        (qref, qfit, err),
        ("finite-volume reference", "constrained ansatz", "ansatz - reference"),
        ("viridis", "viridis", "coolwarm"),
        strict=True,
    ):
        image = ax.pcolormesh(ss, uu, values, shading="auto", cmap=cmap)
        ax.set_aspect("equal")
        ax.set_xlabel("$x_1$")
        ax.set_ylabel("$x_2$")
        ax.set_title(title)
        fig.colorbar(image, ax=ax, shrink=0.85)
    fig.savefig(OUT / "field_and_residual.png", dpi=180)
    plt.close(fig)

    pred = qfit[free]
    obs = qref[free]
    fig, ax = plt.subplots(figsize=(5.5, 5.5), constrained_layout=True)
    ax.hexbin(obs, pred, gridsize=75, mincnt=1, bins="log", cmap="viridis")
    ax.plot([0, 1], [0, 1], "k--", lw=1)
    ax.set(xlabel="reference $q$", ylabel="ansatz $q$", xlim=(0, 1), ylim=(0, 1))
    terms = ", ".join(f"b_{{{m}{n}}}={b:.4g}" for (m, n), b in zip(mode_list, coef, strict=True))
    ax.set_title(f"$q=\\sigma(K\\log(d_A/d_B)+G)$\n$C={np.exp(log_c):.5g}$; {terms}", fontsize=8)
    fig.savefig(OUT / "parity_plot.png", dpi=180)
    plt.close(fig)


def main() -> None:
    rng = np.random.default_rng(20261018)
    ss, uu, qref, free = solve_reference()
    # Exclude the stair-step boundary layer from coefficient fitting; exact circle
    # behavior is already imposed analytically in the ansatz.
    da, db = squared_distances(ss, uu)
    usable = free & (da > 0.015) & (db > 0.015)
    flat = np.flatnonzero(usable)
    rng.shuffle(flat)
    n_train = min(28000, int(0.65 * flat.size))
    train_idx, valid_idx = flat[:n_train], flat[n_train:]
    train = (ss.ravel()[train_idx], uu.ravel()[train_idx], qref.ravel()[train_idx])
    valid = (ss.ravel()[valid_idx], uu.ravel()[valid_idx], qref.ravel()[valid_idx])

    results: list[Metrics] = []
    fitted: dict[str, dict[str, object]] = {}
    # Three explicit iterations: minimal geometry, smooth cubic correction, and
    # richer quintic correction. Each is fitted in direct-L2 and robust forms.
    for degree, name in ((1, "iteration_1_linear"), (3, "iteration_2_cubic"), (5, "iteration_3_quintic")):
        mode_list = modes(degree)
        for robust, formulation in ((False, "direct_L2"), (True, "direct_soft_L1")):
            log_c, coef = fit_direct(*train, mode_list, robust=robust)
            key = f"{name}_{formulation}"
            fitted[key] = {
                "log_c": log_c,
                "c": float(np.exp(log_c)),
                "modes": mode_list,
                "coefficients": coef.tolist(),
            }
            results.append(
                evaluate_candidate(
                    name,
                    formulation,
                    degree,
                    log_c,
                    coef,
                    mode_list,
                    train,
                    valid,
                    rng,
                )
            )

    # Select primarily by held-out error, using PDE residual as a tie-breaker.
    best_index = min(range(len(results)), key=lambda i: (results[i].validation_rmse, results[i].pde_rms))
    best_metric = results[best_index]
    best_key = f"{best_metric.candidate}_{best_metric.formulation}"
    best = fitted[best_key]
    save_plots(
        ss,
        uu,
        qref,
        free,
        float(best["log_c"]),
        np.asarray(best["coefficients"]),
        [tuple(x) for x in best["modes"]],
    )
    with (OUT / "fit_metrics.csv").open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(asdict(results[0])))
        writer.writeheader()
        writer.writerows(asdict(row) for row in results)
    with (OUT / "fit_parameters.json").open("w") as handle:
        json.dump({"selected": best_key, "fits": fitted}, handle, indent=2)
    print(json.dumps({"selected": best_key, "metrics": asdict(best_metric), "parameters": best}, indent=2))


if __name__ == "__main__":
    main()
