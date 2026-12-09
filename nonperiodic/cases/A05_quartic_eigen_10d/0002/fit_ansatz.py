"""Fit and diagnose explicit ansatzes for the separable quartic oscillator.

All reported multidimensional metrics are inferred exactly from normalized
one-dimensional factors.  The reference is an independent harmonic-oscillator
basis diagonalization.
"""

from __future__ import annotations

import csv
from dataclasses import dataclass
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from scipy.integrate import simpson
from scipy.linalg import eigh
from scipy.optimize import least_squares, minimize

DELTA = 0.1
DIM = 10
ROOT = Path(__file__).resolve().parent
X = np.linspace(-8.0, 8.0, 8001)
V = X**2 + DELTA * X**4


def reference_solution(nbasis: int = 120) -> tuple[float, np.ndarray]:
    """Return the 1D spectral reference energy and normalized wavefunction."""
    n = np.arange(nbasis)
    xmat = np.zeros((nbasis, nbasis))
    for j in range(nbasis - 1):
        xmat[j, j + 1] = np.sqrt((j + 1) / 2)
        xmat[j + 1, j] = xmat[j, j + 1]
    hmat = np.diag(2 * n + 1.0) + DELTA * np.linalg.matrix_power(xmat, 4)
    evals, evecs = eigh(hmat, subset_by_index=(0, 0))
    coeff = evecs[:, 0]

    basis = np.empty((nbasis, X.size))
    basis[0] = np.pi ** (-0.25) * np.exp(-X**2 / 2)
    basis[1] = np.sqrt(2) * X * basis[0]
    for k in range(2, nbasis):
        basis[k] = (
            np.sqrt(2 / k) * X * basis[k - 1]
            - np.sqrt((k - 1) / k) * basis[k - 2]
        )
    phi = coeff @ basis
    if phi[X.size // 2] < 0:
        phi *= -1
    phi /= np.sqrt(simpson(phi**2, x=X))
    return float(evals[0]), phi


@dataclass(frozen=True)
class Family:
    name: str
    initial: np.ndarray
    lower: np.ndarray
    upper: np.ndarray

    def pieces(self, p: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
        """Return q, q', q'' for phi proportional to exp(-q)."""
        if self.name == "wkb_exact_asymptotic":
            c, pwr = p
            s = 1 + c * X**2
            sqrt_s = np.sqrt(s)
            k = np.sqrt(DELTA) / (3 * c**1.5)
            q = k * (s**1.5 - 1) + pwr * np.log(s)
            qp = k * 3 * c * X * sqrt_s + 2 * pwr * c * X / s
            qpp = k * (
                3 * c * sqrt_s + 3 * c**2 * X**2 / sqrt_s
            ) + 2 * pwr * c * (1 - c * X**2) / s**2
            return q, qp, qpp
        if self.name == "wkb_uniform":
            c, linear_correction, pwr = p
            s = 1 + c * X**2
            sqrt_s = np.sqrt(s)
            k = np.sqrt(DELTA) / (3 * c**1.5)
            smooth_linear = X**2 / sqrt_s
            q = (
                k * (s**1.5 - 1)
                + linear_correction * smooth_linear
                + pwr * np.log(s)
            )
            qp = (
                k * 3 * c * X * sqrt_s
                + linear_correction * X * (2 + c * X**2) / s**1.5
                + 2 * pwr * c * X / s
            )
            qpp = (
                k * (3 * c * sqrt_s + 3 * c**2 * X**2 / sqrt_s)
                + linear_correction * (2 - c * X**2) / s**2.5
                + 2 * pwr * c * (1 - c * X**2) / s**2
            )
            return q, qp, qpp

        a = p[0]
        if self.name == "gaussian":
            q = a * X**2
            return q, 2 * a * X, np.full_like(X, 2 * a)
        if self.name == "quartic":
            b = p[1]
            q = a * X**2 + b * X**4
            return q, 2 * a * X + 4 * b * X**3, 2 * a + 12 * b * X**2

        c = p[1]
        s = 1 + c * X**2
        sqrt_s = np.sqrt(s)
        k = np.sqrt(DELTA) / (3 * c**1.5)
        tail = s**1.5 - 1 - 1.5 * c * X**2
        q = a * X**2 + k * tail
        qp = 2 * a * X + k * 3 * c * X * (sqrt_s - 1)
        qpp = 2 * a + k * (
            3 * c * (sqrt_s - 1) + 3 * c**2 * X**2 / sqrt_s
        )
        if self.name == "wkb_log":
            pwr = p[2]
            q += pwr * np.log(s)
            qp += 2 * pwr * c * X / s
            qpp += 2 * pwr * c * (1 - c * X**2) / s**2
        return q, qp, qpp


FAMILIES = [
    Family("gaussian", np.array([0.55]), np.array([0.05]), np.array([2.0])),
    Family(
        "quartic",
        np.array([0.50, 0.015]),
        np.array([0.05, 1e-7]),
        np.array([2.0, 0.5]),
    ),
    Family(
        "wkb_tail",
        np.array([0.53, 0.12]),
        np.array([0.05, 0.002]),
        np.array([2.0, 3.0]),
    ),
    Family(
        "wkb_log",
        np.array([0.53, 0.12, 0.0]),
        np.array([0.05, 0.002, -2.0]),
        np.array([2.0, 3.0, 2.0]),
    ),
    Family(
        "wkb_exact_asymptotic",
        np.array([0.09, 0.16]),
        np.array([0.002, -2.0]),
        np.array([3.0, 2.0]),
    ),
    Family(
        "wkb_uniform",
        np.array([0.095, 0.005, 0.16]),
        np.array([0.002, -2.0, -2.0]),
        np.array([3.0, 2.0, 2.0]),
    ),
]


def fields(family: Family, p: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    q, qp, qpp = family.pieces(p)
    raw = np.exp(-q)
    phi = raw / np.sqrt(simpson(raw**2, x=X))
    local_e = qpp - qp**2 + V
    energy = simpson(phi**2 * local_e, x=X)
    return phi, local_e, np.asarray(energy)


def metrics(family: Family, p: np.ndarray, phi_ref: np.ndarray) -> dict[str, float]:
    phi, local_e, energy_arr = fields(family, p)
    energy = float(energy_arr)
    variance = simpson(phi**2 * (local_e - energy) ** 2, x=X)
    overlap_1d = simpson(phi * phi_ref, x=X)
    mask = phi_ref > phi_ref.max() * 1e-7
    log_error = np.max(np.abs(np.log(phi[mask] / phi_ref[mask])))
    return {
        "E_1d": energy,
        "gamma_10d": DIM * energy,
        "residual_1d": np.sqrt(variance),
        "residual_10d": np.sqrt(DIM * variance),
        "overlap_1d": overlap_1d,
        "overlap_10d": overlap_1d**DIM,
        "max_log_error_ref_gt_1e-7": log_error,
    }


def fit_energy(family: Family) -> np.ndarray:
    result = minimize(
        lambda p: float(fields(family, p)[2]),
        family.initial,
        method="Nelder-Mead",
        options={"xatol": 1e-12, "fatol": 1e-14, "maxiter": 10000},
    )
    if not result.success:
        raise RuntimeError(f"energy fit failed for {family.name}: {result.message}")
    if np.any(result.x < family.lower) or np.any(result.x > family.upper):
        raise RuntimeError(f"energy fit left bounds for {family.name}: {result.x}")
    return result.x


def fit_profile(family: Family, phi_ref: np.ndarray) -> np.ndarray:
    center = X.size // 2
    qref = -np.log(np.maximum(phi_ref / phi_ref[center], 1e-300))
    weight = np.sqrt(np.maximum(phi_ref / phi_ref.max(), 0.0))
    mask = phi_ref > phi_ref.max() * 1e-10

    def residual(p: np.ndarray) -> np.ndarray:
        q, _, _ = family.pieces(p)
        return weight[mask] * (q[mask] - qref[mask])

    result = least_squares(
        residual,
        family.initial,
        bounds=(family.lower, family.upper),
        xtol=1e-13,
        ftol=1e-13,
        gtol=1e-13,
        max_nfev=10000,
    )
    if not result.success:
        raise RuntimeError(f"profile fit failed for {family.name}: {result.message}")
    return result.x


def fit_residual(family: Family, start: np.ndarray) -> np.ndarray:
    def objective(p: np.ndarray) -> float:
        phi, local_e, energy_arr = fields(family, p)
        variance = simpson(phi**2 * (local_e - float(energy_arr)) ** 2, x=X)
        return float(np.log(variance))

    bounds = list(zip(family.lower, family.upper, strict=True))
    candidates = [start]
    for method, options in (
        ("L-BFGS-B", {"ftol": 1e-14, "gtol": 1e-10, "maxiter": 10000}),
        ("Powell", {"xtol": 1e-11, "ftol": 1e-13, "maxiter": 5000}),
    ):
        result = minimize(objective, start, method=method, bounds=bounds, options=options)
        if result.success and np.all(result.x >= family.lower) and np.all(
            result.x <= family.upper
        ):
            candidates.append(result.x)
    return min(candidates, key=objective)


def main() -> None:
    e_ref, phi_ref = reference_solution()
    rows: list[dict[str, float | str]] = []
    fitted: dict[tuple[str, str], np.ndarray] = {}
    for family in FAMILIES:
        candidates = {
            "energy": fit_energy(family),
            "profile": fit_profile(family, phi_ref),
        }
        candidates["residual"] = fit_residual(family, candidates["energy"])
        for objective, params in candidates.items():
            fitted[(family.name, objective)] = params
            row: dict[str, float | str] = {
                "family": family.name,
                "objective": objective,
                "parameters": " ".join(f"{z:.12g}" for z in params),
            }
            row.update(metrics(family, params, phi_ref))
            rows.append(row)

    with (ROOT / "fit_results.csv").open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=rows[0].keys())
        writer.writeheader()
        writer.writerows(rows)

    # Diagnostic comparison of the iteration winners; final choice uses the
    # residual fit because it directly controls the eigen-equation defect.
    selected = [
        ("gaussian", "energy"),
        ("quartic", "residual"),
        ("wkb_tail", "residual"),
        ("wkb_log", "residual"),
        ("wkb_uniform", "residual"),
    ]
    fig, axes = plt.subplots(1, 2, figsize=(12, 4.5))
    axes[0].semilogy(X, phi_ref, "k--", lw=2, label=f"reference, E={e_ref:.10f}")
    for name, objective in selected:
        family = next(item for item in FAMILIES if item.name == name)
        params = fitted[(name, objective)]
        phi, local_e, energy_arr = fields(family, params)
        label = f"{name}: " + ", ".join(f"{z:.5g}" for z in params)
        axes[0].semilogy(X, phi, lw=1.4, label=label)
        core = phi_ref > phi_ref.max() * 1e-7
        defect = np.abs(local_e - float(energy_arr))
        axes[1].semilogy(X[core], defect[core] + 1e-15, label=name)
    axes[0].set(xlim=(-5, 5), ylim=(1e-8, 1), xlabel="x", ylabel=r"$\phi(x)$")
    axes[0].legend(fontsize=7)
    axes[0].set_title("One-dimensional factor and fitted parameters")
    axes[1].set(xlabel="x", ylabel=r"$|(-\phi''+V\phi)/\phi-E|$")
    axes[1].legend(fontsize=8)
    axes[1].set_title("Local-energy defect on resolved reference support")
    fig.tight_layout()
    fig.savefig(ROOT / "ansatz_diagnostics.png", dpi=180)
    plt.close(fig)

    # Spectral convergence provides an independent numerical-reference check.
    conv = []
    for nbasis in (30, 50, 80, 120):
        eval_n, _ = reference_solution(nbasis)
        conv.append((nbasis, eval_n, DIM * eval_n))
    np.savetxt(
        ROOT / "reference_convergence.csv",
        np.asarray(conv),
        delimiter=",",
        header="basis_size,E_1d,gamma_10d",
        comments="",
    )
    final_family = next(item for item in FAMILIES if item.name == "wkb_uniform")
    final_params = fitted[("wkb_uniform", "residual")]
    final_q, _, _ = final_family.pieces(final_params)
    norm_1d = 1 / np.sqrt(simpson(np.exp(-2 * final_q), x=X))
    sensitivity_rows = []
    for j in range(final_params.size):
        for relative_change in (-0.01, 0.01):
            varied = final_params.copy()
            varied[j] *= 1 + relative_change
            row = {
                "parameter_index": j,
                "relative_change": relative_change,
            }
            row.update(metrics(final_family, varied, phi_ref))
            sensitivity_rows.append(row)
    with (ROOT / "coefficient_sensitivity.csv").open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=sensitivity_rows[0].keys())
        writer.writeheader()
        writer.writerows(sensitivity_rows)

    print(f"reference E_1d={e_ref:.14f}, gamma={DIM * e_ref:.14f}")
    print(f"final normalization N_1d={norm_1d:.14f}, u(0)={norm_1d**DIM:.14f}")
    for row in rows:
        print(row)


if __name__ == "__main__":
    main()
