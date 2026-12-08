"""Iteration 2: fit a normalized symmetric exponential ansatz."""

import json

import matplotlib.pyplot as plt
import numpy as np
from scipy.optimize import least_squares
from scipy.special import i0

D = 10
C = 1.0511402766738
N_FIT = 60_000
SEED = 20261026


def amplitude(a: float) -> float:
    """Normalization amplitude from E[psi^2]=1 on the periodic box."""
    return float(i0(2.0 * a) ** (-D / 2.0))


def ratio_residual(
    parameters: np.ndarray, cosine: np.ndarray, sine_sq: np.ndarray
) -> np.ndarray:
    a, eigenvalue = parameters
    cosine_sum = cosine.sum(axis=1)
    psi = amplitude(a) * np.exp(a * cosine_sum)
    kinetic_ratio = (a * cosine - a**2 * sine_sq).sum(axis=1)
    potential = (
        -np.exp(2.0 * cosine_sum / D) / C**2
        + (sine_sq / D**2 - cosine / D).sum(axis=1)
        - 3.0
    )
    return kinetic_ratio + psi**2 + potential - eigenvalue


def absolute_residual(
    parameters: np.ndarray, cosine: np.ndarray, sine_sq: np.ndarray
) -> np.ndarray:
    a, _ = parameters
    psi = amplitude(a) * np.exp(a * cosine.sum(axis=1))
    return psi * ratio_residual(parameters, cosine, sine_sq)


rng = np.random.default_rng(SEED)
x = rng.uniform(0.0, 2.0 * np.pi, size=(N_FIT, D))
cosine = np.cos(x)
sine_sq = np.sin(x) ** 2

starts = [np.array([0.0, -3.0]), np.array([0.05, -3.0]), np.array([0.2, -2.0])]
formulations = [
    ("absolute_pde", absolute_residual, "linear"),
    ("divided_by_psi", ratio_residual, "linear"),
    ("robust_absolute_soft_l1", absolute_residual, "soft_l1"),
]
fits = []
for formulation_name, objective, loss in formulations:
    for start in starts:
        result = least_squares(
            objective,
            start,
            args=(cosine, sine_sq),
            bounds=([-0.3, -10.0], [0.4, 5.0]),
            loss=loss,
            f_scale=0.1,
            xtol=1e-13,
            ftol=1e-13,
            gtol=1e-13,
            max_nfev=500,
        )
        fit_absolute_residual = absolute_residual(result.x, cosine, sine_sq)
        singular_values = np.linalg.svd(result.jac, compute_uv=False)
        fits.append(
            {
                "formulation": formulation_name,
                "start_a": float(start[0]),
                "start_lambda": float(start[1]),
                "a": float(result.x[0]),
                "amplitude": amplitude(float(result.x[0])),
                "lambda": float(result.x[1]),
                "absolute_pde_residual_rms": float(
                    np.sqrt(np.mean(fit_absolute_residual**2))
                ),
                "jacobian_condition_number": float(
                    singular_values[0] / singular_values[-1]
                ),
                "optimality": float(result.optimality),
                "function_evaluations": int(result.nfev),
            }
        )

best = min(fits, key=lambda item: item["absolute_pde_residual_rms"])
output = {
    "ansatz": "psi_a(x)=I0(2a)^(-d/2) exp(a sum_i cos(x_i))",
    "fits": fits,
    "best_fit": best,
    "samples": N_FIT,
    "seed": SEED,
}
with open("iteration2_fit.json", "w", encoding="utf-8") as handle:
    json.dump(output, handle, indent=2)

labels = [
    f"{item['formulation'].replace('_absolute', '').replace('_pde', '')}\n"
    f"a0={item['start_a']:.2f}"
    for item in fits
]
values = [item["absolute_pde_residual_rms"] for item in fits]
fig, ax = plt.subplots(figsize=(6.4, 4.2))
ax.bar(labels, values, color="#54966f")
ax.set_yscale("log")
ax.set_ylabel("RMS PDE residual")
ax.set_title("Iteration 2: objectives and initial guesses")
ax.tick_params(axis="x", labelrotation=55, labelsize=7)
fig.tight_layout()
fig.savefig("iteration2_multistart_fit.png", dpi=180)
plt.close(fig)

print(json.dumps(output, indent=2))
