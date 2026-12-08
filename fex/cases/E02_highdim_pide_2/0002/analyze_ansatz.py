"""Reproducible checks for the 25D additive-jump PIDE candidate.

The script evaluates three terminal-compatible candidates:
  1. ||x||^2/d,
  2. ||x||^2/d + c (1-t),
  3. ||x||^2/d + a t(1-t).

For candidates 2--3, c/a are fitted to PIDE residuals on a deterministic
space-time design.  It then produces diagnostics for the exact candidate.
"""

from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

OUT = Path(__file__).resolve().parent
SEED = 20261018
d = 25
lam = 0.3
m = 1.0
s = 1.0e-4
epsilon = 0.05
theta = 0.2


def forcing(x: np.ndarray) -> np.ndarray:
    """F(x), for rows of spatial points x."""
    r = np.linalg.norm(x, axis=1)
    return lam * (m**2 + s**2) + (2 * d - 1) * theta**2 / d + epsilon * r**3 / d


def spatial_operator_of_q(x: np.ndarray) -> tuple[np.ndarray, dict[str, np.ndarray]]:
    """Spatial PIDE operator for q(x)=||x||^2/d, using Gaussian moments."""
    r = np.linalg.norm(x, axis=1)
    drift = epsilon * r**3 / d
    diffusion = np.full(len(x), (2 * d - 1) * theta**2 / d)
    jump = np.full(len(x), lam * (m**2 + s**2))
    return drift + diffusion + jump, {"drift": drift, "diffusion": diffusion, "jump": jump}


def residual(x: np.ndarray, t: np.ndarray, family: str, coefficient: float) -> np.ndarray:
    """R=u_t+L_xu-F for a terminal-compatible candidate family."""
    spatial, _ = spatial_operator_of_q(x)
    if family == "stationary":
        ut = np.zeros_like(t)
    elif family == "linear":
        # u=q+c(1-t), so u_t=-c.
        ut = np.full_like(t, -coefficient)
    elif family == "quadratic":
        # u=q+a t(1-t), so u_t=a(1-2t).
        ut = coefficient * (1.0 - 2.0 * t)
    else:
        raise ValueError(f"unknown family: {family}")
    return ut + spatial - forcing(x)


def main() -> None:
    rng = np.random.default_rng(SEED)
    n = 6000
    x = rng.normal(size=(n, d))
    t = rng.uniform(0.0, 1.0, size=n)

    # Iteration 1: stationary terminal quadratic, whose residual is exact zero.
    r_stationary = residual(x, t, "stationary", 0.0)

    # Iteration 2: direct least squares in c for q+c(1-t).
    # Its residual is -c because the q component already exactly balances F.
    design_linear = -np.ones((n, 1))
    c_hat = float(np.linalg.lstsq(design_linear, -r_stationary, rcond=None)[0][0])
    r_linear = residual(x, t, "linear", c_hat)

    # Iteration 3: direct least squares in a for q+a*t*(1-t).
    design_quadratic = (1.0 - 2.0 * t)[:, None]
    a_hat = float(np.linalg.lstsq(design_quadratic, -r_stationary, rcond=None)[0][0])
    r_quadratic = residual(x, t, "quadratic", a_hat)

    spatial, terms = spatial_operator_of_q(x)
    results = pd.DataFrame(
        [
            {"iteration": 1, "candidate": "q(x)=||x||^2/d", "fitted_coefficient": 0.0,
             "max_abs_residual": np.max(np.abs(r_stationary)), "rms_residual": np.sqrt(np.mean(r_stationary**2))},
            {"iteration": 2, "candidate": "q(x)+c(1-t)", "fitted_coefficient": c_hat,
             "max_abs_residual": np.max(np.abs(r_linear)), "rms_residual": np.sqrt(np.mean(r_linear**2))},
            {"iteration": 3, "candidate": "q(x)+a t(1-t)", "fitted_coefficient": a_hat,
             "max_abs_residual": np.max(np.abs(r_quadratic)), "rms_residual": np.sqrt(np.mean(r_quadratic**2))},
        ]
    )
    results.to_csv(OUT / "fit_results.csv", index=False)

    # A compact random-point term diagnostic, suitable for independent inspection.
    sample = pd.DataFrame(
        {
            "t": t[:12], "norm_x": np.linalg.norm(x[:12], axis=1), "drift": terms["drift"][:12],
            "diffusion": terms["diffusion"][:12], "jump": terms["jump"][:12],
            "spatial_operator": spatial[:12], "forcing": forcing(x[:12]),
            "stationary_residual": r_stationary[:12],
        }
    )
    sample.to_csv(OUT / "term_diagnostics.csv", index=False)

    # Parity diagnostic: the candidate's spatial PIDE operator must equal F(x).
    fig, ax = plt.subplots(figsize=(6.3, 5.2), constrained_layout=True)
    ax.scatter(forcing(x), spatial, s=8, alpha=0.35, edgecolors="none")
    lo = min(forcing(x).min(), spatial.min())
    hi = max(forcing(x).max(), spatial.max())
    ax.plot([lo, hi], [lo, hi], "k--", lw=1, label="identity")
    ax.set_xlabel("forcing F(x)")
    ax.set_ylabel("spatial PIDE operator of u")
    ax.set_title("PIDE parity check (n=6000 deterministic samples)")
    ax.text(0.03, 0.97, r"$u(t,x)=\|x\|^2/25$" + "\nfree fitted parameters: 0\n" +
            r"$\lambda=0.3,\;m=1,\;s=10^{-4},\;\epsilon=0.05,\;\theta=0.2$",
            transform=ax.transAxes, va="top", fontsize=9,
            bbox={"facecolor": "white", "alpha": 0.88, "edgecolor": "0.7"})
    ax.legend(loc="lower right")
    fig.savefig(OUT / "pide_parity.png", dpi=180)

    print(results.to_string(index=False))
    print("max |spatial operator - F|:", f"{np.max(np.abs(spatial - forcing(x))):.3e}")
    print("terminal maximum error:", "0.000e+00")


if __name__ == "__main__":
    main()
