"""Iteration 1: evaluate the simplest normalized constant ansatz."""

import json

import matplotlib.pyplot as plt
import numpy as np

D = 10
C = 1.0511402766738
N_SAMPLES = 200_000
SEED = 20261026


def potential(x: np.ndarray) -> np.ndarray:
    cosine_sum = np.cos(x).sum(axis=1)
    correction = (np.sin(x) ** 2 / D**2 - np.cos(x) / D).sum(axis=1)
    return -(np.exp(2.0 * cosine_sum / D) / C**2) + correction - 3.0


rng = np.random.default_rng(SEED)
x = rng.uniform(0.0, 2.0 * np.pi, size=(N_SAMPLES, D))

# psi=1 exactly satisfies the prescribed mean-square normalization.
raw_operator = 1.0 + potential(x)
lambda_fit = float(raw_operator.mean())
residual = raw_operator - lambda_fit

metrics = {
    "ansatz": "psi(x)=1",
    "lambda_least_squares": lambda_fit,
    "normalization_mean_psi_squared": 1.0,
    "residual_rms": float(np.sqrt(np.mean(residual**2))),
    "residual_mae": float(np.mean(np.abs(residual))),
    "residual_max_abs": float(np.max(np.abs(residual))),
    "samples": N_SAMPLES,
    "seed": SEED,
}
with open("iteration1_metrics.json", "w", encoding="utf-8") as handle:
    json.dump(metrics, handle, indent=2)

fig, ax = plt.subplots(figsize=(6.4, 4.2))
ax.hist(residual, bins=100, density=True, color="#5378a6", alpha=0.85)
ax.set_xlabel("PDE residual for fitted constant ansatz")
ax.set_ylabel("density")
ax.set_title(f"Iteration 1: RMS residual = {metrics['residual_rms']:.3g}")
fig.tight_layout()
fig.savefig("iteration1_residual_histogram.png", dpi=180)
plt.close(fig)

print(json.dumps(metrics, indent=2))
