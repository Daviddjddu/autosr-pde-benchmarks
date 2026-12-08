"""Reproducible checks for the 24D stationary Schrodinger ansatz.

The three candidates are evaluated in the same residual formulation:
  R[u] = -Delta u + u**3 + (-(1/9) exp(2C) + Q - C) u.
No fitted data are supplied, so coefficient selection uses exact cancellation and
the stated mean constraint, then finite-sample numerical checks are reported.
"""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np
from scipy.integrate import quad

D = 24
SEED = 20261018
N_SAMPLES = 100_000
OUTDIR = Path(__file__).resolve().parent


def cq(x: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Return C and Q for points in shape (n, D)."""
    c = np.cos(x).sum(axis=1) / D
    q = np.square(np.sin(x)).sum(axis=1) / D**2
    return c, q


def residual_exp(x: np.ndarray, amplitude: float) -> np.ndarray:
    """Exact residual for u=A exp(C), obtained using Delta C=-C, |grad C|^2=Q."""
    c, q = cq(x)
    u = amplitude * np.exp(c)
    lap_u = u * (-c + q)
    v = -(1 / 9) * np.exp(2 * c) + q - c
    return -lap_u + u**3 + v * u


def residual_constant(x: np.ndarray, amplitude: float) -> np.ndarray:
    """Residual for the constant candidate u=A."""
    c, q = cq(x)
    v = -(1 / 9) * np.exp(2 * c) + q - c
    return amplitude**3 + v * amplitude


def mean_exp(amplitude: float) -> float:
    """Normalized 24D mean of A exp(C), evaluated by 1D quadrature/product."""
    one_dimensional_mean = quad(
        lambda s: np.exp(np.cos(s) / D), -1, 1, epsabs=1e-12, epsrel=1e-12
    )[0] / 2
    return amplitude * one_dimensional_mean**D


def metrics(r: np.ndarray) -> dict[str, float]:
    return {
        "rms_residual": float(np.sqrt(np.mean(r**2))),
        "max_abs_residual": float(np.max(np.abs(r))),
        "mean_abs_residual": float(np.mean(np.abs(r))),
    }


def main() -> None:
    rng = np.random.default_rng(SEED)
    x = rng.uniform(-1, 1, size=(N_SAMPLES, D))
    target_mean = mean_exp(1 / 3)

    # Iteration 1: a constant obeying the mean but unable to track V(x).
    constant_amplitude = target_mean
    # Iteration 2: e^C has the Laplacian terms built into Q-C, but the
    # amplitude 1 leaves a nonlinear-potential mismatch.
    # Iteration 3: equating A^3 exp(3C) with (1/9) A exp(3C) gives A=1/3.
    candidates = {
        "iteration_1_constant_mean_matched": {
            "formula": "u=A, A=m",
            "metrics": metrics(residual_constant(x, constant_amplitude)),
            "mean": constant_amplitude,
        },
        "iteration_2_unscaled_exponential": {
            "formula": "u=exp(C)",
            "metrics": metrics(residual_exp(x, 1.0)),
            "mean": mean_exp(1.0),
        },
        "iteration_3_exact_exponential": {
            "formula": "u=(1/3) exp(C)",
            "metrics": metrics(residual_exp(x, 1 / 3)),
            "mean": target_mean,
        },
    }
    report = {
        "dimension": D,
        "seed": SEED,
        "sample_count": N_SAMPLES,
        "target_mean_m": target_mean,
        "candidate_results": candidates,
        "amplitude_identity": "R[A exp(C)] = A (A^2 - 1/9) exp(3C)",
        "mean_identity": "mean[A exp(C)] = A*(0.5*integral_-1^1 exp(cos(s)/24) ds)^24",
    }
    (OUTDIR / "diagnostics.json").write_text(json.dumps(report, indent=2) + "\n")
    print(json.dumps(report, indent=2))


if __name__ == "__main__":
    main()
