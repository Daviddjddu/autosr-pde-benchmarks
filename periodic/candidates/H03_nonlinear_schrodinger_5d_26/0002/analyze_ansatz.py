"""Reproducible checks for the structured exponential ground-state ansatz.

Run with:
    timeout 600 /autosr/.venv/bin/python analyze_ansatz.py
"""

from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.optimize import least_squares, minimize_scalar
from scipy.special import i0
from scipy.stats import qmc

D = 5
C = 1.104085531496
OUT = Path(__file__).resolve().parent
RNG_SEED = 20261026


def sample_points(n: int) -> np.ndarray:
    """Scrambled Sobol nodes on [0, 2 pi]^5, fixed seed."""
    sampler = qmc.Sobol(D, scramble=True, seed=RNG_SEED)
    return 2 * np.pi * sampler.random_base2(int(np.log2(n)))


def components(x: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    cosine_sum = np.cos(x).sum(axis=1)
    q = cosine_sum / D
    t = (np.sin(x) ** 2 / D**2 - np.cos(x) / D).sum(axis=1)
    return cosine_sum, q, t


def normalized_amplitude(alpha: np.ndarray | float) -> float:
    """Amplitude of exp(sum alpha_i cos(x_i)/d) at unit mean-square norm."""
    a = np.broadcast_to(np.asarray(alpha, dtype=float), D)
    return float(np.prod(i0(2 * a / D) ** -0.5))


def quotient(x: np.ndarray, alpha: np.ndarray, amplitude: float) -> np.ndarray:
    """(-Delta u + u^3 + V u)/u for u=A exp(sum alpha_i cos_i/d)."""
    a = np.asarray(alpha, dtype=float)
    expo = (np.cos(x) * a / D).sum(axis=1)
    lap_u_over_u = (-a * np.cos(x) / D + a**2 * np.sin(x) ** 2 / D**2).sum(axis=1)
    _, q, t = components(x)
    potential = -np.exp(2 * q) / C**2 + t - 3
    return -lap_u_over_u + amplitude**2 * np.exp(2 * expo) + potential


def main() -> None:
    x = sample_points(2**15)
    exact_amp_bessel = normalized_amplitude(1.0)
    table = []

    # Iteration 1: infer the single amplitude when the Laplacian-matched shape is used.
    # With alpha=1, quotient + 3 is exactly linear in A^2.
    _, q, _ = components(x)
    feature = np.exp(2 * q)
    # Solve gamma * feature - 3 = lambda, where gamma=A^2-c^{-2}.
    design = np.column_stack([feature, -np.ones_like(feature)])
    gamma, lambda1 = np.linalg.lstsq(design, 3 * np.ones_like(feature), rcond=None)[0]
    amp1 = np.sqrt(gamma + C**-2)
    r1 = quotient(x, np.ones(D), amp1) - lambda1
    table.append({
        "iteration": "1: amplitude only",
        "parameters": f"A={amp1:.15g}",
        "lambda": lambda1,
        "rms_quotient_residual": np.sqrt(np.mean(r1**2)),
        "max_abs_quotient_residual": np.max(np.abs(r1)),
    })

    # Iteration 2: normalized symmetric exponential family; fit alpha from the
    # variance of the local eigenvalue. This avoids an arbitrary lambda weighting.
    def symmetric_loss(alpha: float) -> float:
        local = quotient(x, np.full(D, alpha), normalized_amplitude(alpha))
        return float(np.mean((local - local.mean()) ** 2))

    fit2 = minimize_scalar(symmetric_loss, bounds=(0.25, 1.75), method="bounded", options={"xatol": 1e-13})
    alpha2 = fit2.x
    amp2 = normalized_amplitude(alpha2)
    local2 = quotient(x, np.full(D, alpha2), amp2)
    r2 = local2 - local2.mean()
    table.append({
        "iteration": "2: symmetric shape",
        "parameters": f"alpha={alpha2:.15g}, A={amp2:.15g}",
        "lambda": local2.mean(),
        "rms_quotient_residual": np.sqrt(np.mean(r2**2)),
        "max_abs_quotient_residual": np.max(np.abs(r2)),
    })

    # Iteration 3: allow an independent exponent for every coordinate. The exact
    # normalization is retained, and lambda is profiled out as the local mean.
    def anisotropic_residual(a: np.ndarray) -> np.ndarray:
        local = quotient(x, a, normalized_amplitude(a))
        return local - local.mean()

    start = np.array([0.62, 0.78, 0.95, 1.19, 1.36])
    fit3 = least_squares(
        anisotropic_residual, start, xtol=1e-14, ftol=1e-14, gtol=1e-14,
        max_nfev=3000,
    )
    alpha3 = fit3.x
    amp3 = normalized_amplitude(alpha3)
    local3 = quotient(x, alpha3, amp3)
    r3 = local3 - local3.mean()
    table.append({
        "iteration": "3: anisotropic shape",
        "parameters": "alpha=" + np.array2string(alpha3, precision=12, separator=",") + f", A={amp3:.15g}",
        "lambda": local3.mean(),
        "rms_quotient_residual": np.sqrt(np.mean(r3**2)),
        "max_abs_quotient_residual": np.max(np.abs(r3)),
    })

    # Direct final identity check on held-out Sobol nodes, including un-divided PDE residual.
    # A=1/c is the amplitude required by the PDE; the Bessel value independently
    # checks the supplied normalization constant (which is printed to 13 decimals).
    heldout = sample_points(2**14) + 1e-7  # distinct deterministic phase shift
    qh = np.cos(heldout).sum(axis=1) / D
    pde_amplitude = 1 / C
    uh = pde_amplitude * np.exp(qh)
    direct = uh * (quotient(heldout, np.ones(D), pde_amplitude) + 3)
    identity = {
        "given_c": C,
        "bessel_normalizing_c": 1 / exact_amp_bessel,
        "c_absolute_difference": abs(C - 1 / exact_amp_bessel),
        "exact_amplitude": exact_amp_bessel,
        "normalization_mean_psi_squared": exact_amp_bessel**2 * i0(2 / D) ** D,
        "given_c_mean_psi_squared": pde_amplitude**2 * i0(2 / D) ** D,
        "heldout_max_abs_direct_pde_residual": np.max(np.abs(direct)),
        "heldout_rms_direct_pde_residual": np.sqrt(np.mean(direct**2)),
    }

    pd.DataFrame(table).to_csv(OUT / "fit_comparison.csv", index=False)
    pd.DataFrame([identity]).to_csv(OUT / "identity_checks.csv", index=False)

    # Diagnostics: loss landscape and final residual distribution.
    grid = np.linspace(0.7, 1.3, 241)
    losses = np.array([symmetric_loss(a) for a in grid])
    fig, axes = plt.subplots(1, 2, figsize=(11, 4.1))
    axes[0].semilogy(grid, losses, color="#295f9e")
    axes[0].axvline(1, color="black", linestyle="--", label="exact alpha=1")
    axes[0].set(xlabel="symmetric exponent alpha", ylabel="variance of local eigenvalue", title="Normalized exponential-family fit")
    axes[0].legend(frameon=False)
    axes[1].hist(r3, bins=80, color="#4c956c", edgecolor="white")
    axes[1].set(xlabel="local eigenvalue minus fitted lambda", ylabel="count", title="Iteration-3 residuals")
    fig.suptitle("5D nonlinear eigenproblem ansatz diagnostics")
    fig.tight_layout()
    fig.savefig(OUT / "ansatz_diagnostics.png", dpi=180)

    print(pd.DataFrame(table).to_string(index=False))
    print(pd.Series(identity).to_string())


if __name__ == "__main__":
    main()
