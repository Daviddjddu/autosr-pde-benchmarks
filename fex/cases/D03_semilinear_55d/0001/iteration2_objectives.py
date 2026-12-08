"""Iteration 2: compare fitting formulations for u=A*exp(beta*C)."""

from __future__ import annotations

import csv
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from scipy.optimize import least_squares

D = 55
SEED = 20261019
OUT = Path(__file__).resolve().parent


def features(x: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    return np.cos(x).mean(axis=1), np.square(np.sin(x)).sum(axis=1) / D**2


def target_f(c: np.ndarray, q: np.ndarray) -> np.ndarray:
    return (c - q + 1.0) * np.exp(c) + np.exp(2.0 * c)


def prediction(
    theta: np.ndarray, c: np.ndarray, q: np.ndarray
) -> tuple[np.ndarray, np.ndarray]:
    log_a, beta = theta
    u = np.exp(log_a + beta * c)
    lhs = u * (beta * c - beta**2 * q + 1.0) + u**2
    return u, lhs


def objective(
    theta: np.ndarray,
    c_int: np.ndarray,
    q_int: np.ndarray,
    c_bnd: np.ndarray,
    f_obs: np.ndarray,
    g_obs: np.ndarray,
    kind: str,
) -> np.ndarray:
    _, lhs = prediction(theta, c_int, q_int)
    u_bnd = np.exp(theta[0] + theta[1] * c_bnd)
    if kind == "absolute" or kind == "robust_absolute":
        r_int = lhs - f_obs
        r_bnd = u_bnd - g_obs
    elif kind == "relative":
        r_int = (lhs - f_obs) / f_obs
        r_bnd = (u_bnd - g_obs) / g_obs
    elif kind == "logarithmic":
        # Bounds beta>=0 ensure the LHS stays positive on this domain.
        if np.any(lhs <= 0.0):
            raise ValueError("logarithmic objective encountered nonpositive PDE LHS")
        r_int = np.log(lhs) - np.log(f_obs)
        r_bnd = np.log(u_bnd) - np.log(g_obs)
    else:
        raise ValueError(f"unknown objective: {kind}")
    return np.concatenate(
        [r_int / np.sqrt(c_int.size), r_bnd / np.sqrt(c_bnd.size)]
    )


def make_points(
    rng: np.random.Generator, n_int: int, n_bnd: int
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    x_int = rng.uniform(-1.0, 1.0, size=(n_int, D))
    x_bnd = rng.uniform(-1.0, 1.0, size=(n_bnd, D))
    coordinate = rng.integers(0, D, size=n_bnd)
    x_bnd[np.arange(n_bnd), coordinate] = rng.choice([-1.0, 1.0], n_bnd)
    c_int, q_int = features(x_int)
    c_bnd, _ = features(x_bnd)
    return c_int, q_int, c_bnd


def fit_one(
    kind: str,
    c_int: np.ndarray,
    q_int: np.ndarray,
    c_bnd: np.ndarray,
    f_obs: np.ndarray,
    g_obs: np.ndarray,
) -> object:
    loss = "soft_l1" if kind == "robust_absolute" else "linear"
    return least_squares(
        objective,
        x0=np.array([-0.7, 1.8]),
        bounds=([-4.0, 0.0], [4.0, 2.5]),
        args=(c_int, q_int, c_bnd, f_obs, g_obs, kind),
        loss=loss,
        f_scale=0.01,
        xtol=1e-14,
        ftol=1e-14,
        gtol=1e-14,
        max_nfev=5000,
    )


def main() -> None:
    rng = np.random.default_rng(SEED)
    c_train, q_train, cb_train = make_points(rng, 5000, 2500)
    c_test, q_test, cb_test = make_points(rng, 20000, 10000)
    f_train = target_f(c_train, q_train)
    g_train = np.exp(cb_train)
    f_test = target_f(c_test, q_test)
    g_test = np.exp(cb_test)

    kinds = ["absolute", "relative", "logarithmic", "robust_absolute"]
    rows: list[dict[str, float | str | int | bool]] = []
    fits: dict[str, object] = {}
    for kind in kinds:
        fit = fit_one(kind, c_train, q_train, cb_train, f_train, g_train)
        fits[kind] = fit
        u_test, lhs_test = prediction(fit.x, c_test, q_test)
        del u_test
        boundary_test = np.exp(fit.x[0] + fit.x[1] * cb_test)
        singular_values = np.linalg.svd(fit.jac, compute_uv=False)
        rows.append(
            {
                "objective": kind,
                "success": fit.success,
                "nfev": fit.nfev,
                "A": float(np.exp(fit.x[0])),
                "beta": float(fit.x[1]),
                "pde_test_rmse": float(np.sqrt(np.mean((lhs_test - f_test) ** 2))),
                "pde_test_max_abs": float(np.max(np.abs(lhs_test - f_test))),
                "boundary_test_max_abs": float(
                    np.max(np.abs(boundary_test - g_test))
                ),
                "jacobian_condition": float(singular_values[0] / singular_values[-1]),
            }
        )

    with (OUT / "iteration2_objective_comparison.csv").open(
        "w", newline="", encoding="utf-8"
    ) as handle:
        writer = csv.DictWriter(handle, fieldnames=rows[0].keys())
        writer.writeheader()
        writer.writerows(rows)

    # Sensitivity under tiny relative perturbations to the supplied f and g values.
    sensitivity: list[dict[str, float | str | int]] = []
    for kind in kinds:
        for trial in range(20):
            f_noisy = f_train * (1.0 + 1e-5 * rng.standard_normal(f_train.size))
            g_noisy = g_train * (1.0 + 1e-5 * rng.standard_normal(g_train.size))
            fit = fit_one(kind, c_train, q_train, cb_train, f_noisy, g_noisy)
            sensitivity.append(
                {
                    "objective": kind,
                    "trial": trial,
                    "A": float(np.exp(fit.x[0])),
                    "beta": float(fit.x[1]),
                }
            )
    with (OUT / "iteration2_noise_sensitivity.csv").open(
        "w", newline="", encoding="utf-8"
    ) as handle:
        writer = csv.DictWriter(handle, fieldnames=sensitivity[0].keys())
        writer.writeheader()
        writer.writerows(sensitivity)

    # Parity plot for the selected exact-compatible direct formulation.
    fit = fits["absolute"]
    _, lhs_test = prediction(fit.x, c_test, q_test)
    figure, axis = plt.subplots(figsize=(6.0, 5.5))
    axis.scatter(f_test, lhs_test, s=5, alpha=0.2, color="#255f85")
    limits = [min(f_test.min(), lhs_test.min()), max(f_test.max(), lhs_test.max())]
    axis.plot(limits, limits, "k--", linewidth=1.2)
    axis.set(xlabel="given f", ylabel="ansatz PDE left side", xlim=limits, ylim=limits)
    axis.set_title("Independent collocation parity")
    axis.text(
        0.03,
        0.97,
        "$u=A\\exp(\\beta C)$\n"
        f"$A={np.exp(fit.x[0]):.12g}$, $\\beta={fit.x[1]:.12g}$",
        transform=axis.transAxes,
        va="top",
        bbox={"facecolor": "white", "alpha": 0.85, "edgecolor": "0.7"},
    )
    figure.tight_layout()
    figure.savefig(OUT / "iteration2_parity.png", dpi=180)
    plt.close(figure)

    print("objective comparison")
    for row in rows:
        print(row)
    print("noise sensitivity (parameter standard deviations by objective)")
    for kind in kinds:
        values = np.array(
            [[row["A"], row["beta"]] for row in sensitivity if row["objective"] == kind]
        )
        print(kind, values.std(axis=0, ddof=1))


if __name__ == "__main__":
    main()
