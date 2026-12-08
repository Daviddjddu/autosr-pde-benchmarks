"""Iteration 3: independent exact-candidate and ground-state diagnostics."""

import csv
import json

import matplotlib.pyplot as plt
import numpy as np
from scipy.special import i0

D = 10
C_GIVEN = 1.0511402766738
N_SAMPLES = 250_000
SEED = 20261027
A_EXACT = 1.0 / C_GIVEN


def normalized_amplitude(a: float) -> float:
    return float(i0(2.0 * a) ** (-D / 2.0))


def pde_components(
    a: float, x: np.ndarray
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    cosine = np.cos(x)
    sine_sq = np.sin(x) ** 2
    cosine_sum = cosine.sum(axis=1)
    psi = normalized_amplitude(a) * np.exp(a * cosine_sum)
    kinetic_ratio = (a * cosine - a**2 * sine_sq).sum(axis=1)
    potential = (
        -np.exp(2.0 * cosine_sum / D) / C_GIVEN**2
        + (sine_sq / D**2 - cosine / D).sum(axis=1)
        - 3.0
    )
    operator = psi * (kinetic_ratio + psi**2 + potential)
    return psi, operator, potential


rng = np.random.default_rng(SEED)
x = rng.uniform(0.0, 2.0 * np.pi, size=(N_SAMPLES, D))

c_from_normalization = float(i0(2.0 / D) ** (D / 2.0))
psi, operator, _ = pde_components(1.0 / D, x)
lambda_fit = float(np.dot(psi, operator) / np.dot(psi, psi))
residual = operator - lambda_fit * psi

# Profile the normalized family, eliminating lambda by least squares at each a.
a_grid = np.linspace(0.07, 0.13, 121)
profile_rows = []
for a in a_grid:
    psi_a, operator_a, _ = pde_components(float(a), x)
    lambda_a = float(np.dot(psi_a, operator_a) / np.dot(psi_a, psi_a))
    rms_a = float(np.sqrt(np.mean((operator_a - lambda_a * psi_a) ** 2)))
    profile_rows.append((float(a), lambda_a, rms_a))

with open("iteration3_sensitivity.csv", "w", encoding="utf-8", newline="") as handle:
    writer = csv.writer(handle)
    writer.writerow(["a", "profiled_lambda", "residual_rms"])
    writer.writerows(profile_rows)

# Numerically test the analytic nonnegative energy-gap identity using smooth
# positive perturbations u=scale*phi*(1+eps*cos(x_1)); expectations are box averages.
ground_state_checks = []
cos_x1 = np.cos(x[:, 0])
sin_x1 = np.sin(x[:, 0])
phi = A_EXACT * np.exp(np.cos(x).sum(axis=1) / D)
for epsilon in (0.05, 0.15, 0.30, 0.60):
    ratio_raw = 1.0 + epsilon * cos_x1
    scale = float(1.0 / np.sqrt(np.mean((phi * ratio_raw) ** 2)))
    ratio = scale * ratio_raw
    u = phi * ratio
    grad_ratio_sq = (scale * epsilon * sin_x1) ** 2
    gap_certificate = float(
        0.5 * np.mean(phi**2 * grad_ratio_sq)
        + 0.25 * np.mean((u**2 - phi**2) ** 2)
    )
    ground_state_checks.append(
        {
            "epsilon": epsilon,
            "normalization_mean_u_squared": float(np.mean(u**2)),
            "energy_gap_per_unit_volume": gap_certificate,
        }
    )

metrics = {
    "candidate": "psi=c^(-1) exp(sum_i cos(x_i)/d), lambda=-3",
    "c_given": C_GIVEN,
    "c_from_normalization": c_from_normalization,
    "c_absolute_difference": abs(C_GIVEN - c_from_normalization),
    "analytic_normalization_mean_psi_squared_using_given_c": float(
        i0(2.0 / D) ** D / C_GIVEN**2
    ),
    "sample_normalization_mean_psi_squared": float(np.mean(psi**2)),
    "fitted_lambda": lambda_fit,
    "lambda_absolute_error_from_minus_3": abs(lambda_fit + 3.0),
    "residual_rms": float(np.sqrt(np.mean(residual**2))),
    "residual_max_abs": float(np.max(np.abs(residual))),
    "ground_state_perturbation_checks": ground_state_checks,
    "samples": N_SAMPLES,
    "seed": SEED,
}
with open("iteration3_metrics.json", "w", encoding="utf-8") as handle:
    json.dump(metrics, handle, indent=2)

fig, ax = plt.subplots(figsize=(6.4, 4.2))
ax.semilogy(
    [row[0] for row in profile_rows],
    [row[2] for row in profile_rows],
    color="#a34d4d",
    linewidth=2,
)
ax.axvline(1.0 / D, color="black", linestyle="--", linewidth=1, label="a=1/d")
ax.set_xlabel("exponential coefficient a")
ax.set_ylabel("profiled RMS PDE residual")
ax.set_title("Iteration 3: sensitivity within the normalized family")
ax.legend()
fig.tight_layout()
fig.savefig("iteration3_sensitivity.png", dpi=180)
plt.close(fig)

print(json.dumps(metrics, indent=2))
