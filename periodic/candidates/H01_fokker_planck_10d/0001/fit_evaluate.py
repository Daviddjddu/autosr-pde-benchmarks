"""Reproducible three-stage ansatz evaluation for the 10D periodic FP problem.

The script compares Taylor approximations to the exact Boltzmann form, computes
the normalization by both scrambled Sobol integration and a Fourier--Bessel
series, and checks the exact PDE residual with periodic finite differences.
"""

from __future__ import annotations

import csv
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from scipy import special
from scipy.stats import qmc

OUT = Path(__file__).resolve().parent
C = np.array([0.1, 0.3, 0.2, 0.5, 0.2, 0.1, 0.3, 0.4, 0.2, 0.2])
D = C.size
VOLUME = (2.0 * np.pi) ** D
SEEDS = (104729, 130363, 155921, 181081, 206369, 231677, 257053, 282793)
SOBOL_POWER = 18


def fields(x: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Return V, |grad V|^2, and Laplacian V at row-wise sample points."""
    inner = np.cos(x) @ C
    sin_inner = np.sin(inner)
    cos_inner = np.cos(inner)
    v = sin_inner
    ds = -np.sin(x) * C
    d2s = -np.cos(x) * C
    grad_v = cos_inner[:, None] * ds
    lap_v = (-sin_inner[:, None] * ds**2 + cos_inner[:, None] * d2s).sum(axis=1)
    grad_v_sq = (grad_v**2).sum(axis=1)
    return v, grad_v_sq, lap_v


def polynomial(stage: int, v: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """f(V), f'(V), f''(V) for stages 1--3."""
    if stage == 1:
        return 1.0 - v, -np.ones_like(v), np.zeros_like(v)
    if stage == 2:
        return 1.0 - v + 0.5 * v**2, -1.0 + v, np.ones_like(v)
    if stage == 3:
        f = np.exp(-v)
        return f, -f, f
    raise ValueError(f"unknown stage {stage}")


def operator_residual(
    f: np.ndarray,
    fp: np.ndarray,
    fpp: np.ndarray,
    grad_v_sq: np.ndarray,
    lap_v: np.ndarray,
) -> np.ndarray:
    """L[f(V)] for L=-Delta-div(. grad V), before amplitude scaling."""
    return -(fpp + fp) * grad_v_sq - (fp + f) * lap_v


def bessel_mean_exp_minus_2v(tol: float = 1e-15) -> tuple[float, int, float]:
    """Compute E exp(-2 sin(sum c_i cos x_i)) from its Fourier series."""
    total = float(special.iv(0, 2.0))
    last_term = np.inf
    # Odd harmonics vanish because cos(n*pi/2)=0; retain a general expression.
    for n in range(1, 201):
        term = float(
            2.0
            * special.iv(n, 2.0)
            * np.prod(special.j0(n * C))
            * np.cos(n * np.pi / 2.0)
        )
        total += term
        last_term = abs(term)
        if n >= 12 and last_term < tol:
            return total, n, last_term
    raise RuntimeError("Fourier--Bessel normalization did not converge")


def sobol_stage_statistics() -> tuple[list[dict[str, float]], np.ndarray]:
    """Evaluate every stage on several independent scrambled Sobol designs."""
    per_seed = np.empty((len(SEEDS), 3, 4))
    # columns: mean f^2, normalized RMS residual, max residual, Rayleigh quotient
    for seed_index, seed in enumerate(SEEDS):
        u = qmc.Sobol(D, scramble=True, seed=seed).random_base2(SOBOL_POWER)
        x = 2.0 * np.pi * u
        v, grad_v_sq, lap_v = fields(x)
        for stage in range(1, 4):
            f, fp, fpp = polynomial(stage, v)
            mean_f2 = float(np.mean(f**2))
            amplitude = mean_f2**-0.5
            residual = amplitude * operator_residual(f, fp, fpp, grad_v_sq, lap_v)
            # Since L is not self-adjoint in unweighted L2, this quotient is
            # only a descriptive projection, not a variational upper bound.
            rayleigh = float(np.mean((amplitude * f) * residual))
            per_seed[seed_index, stage - 1] = (
                mean_f2,
                float(np.sqrt(np.mean(residual**2))),
                float(np.max(np.abs(residual))),
                rayleigh,
            )

    rows: list[dict[str, float]] = []
    labels = ("linear 1-V", "quadratic 1-V+V^2/2", "exponential exp(-V)")
    for stage, label in enumerate(labels):
        vals = per_seed[:, stage]
        rows.append(
            {
                "stage": float(stage + 1),
                "label": label,
                "normalization_mean": float(vals[:, 0].mean()),
                "normalization_seed_sd": float(vals[:, 0].std(ddof=1)),
                "rms_pde_residual": float(vals[:, 1].mean()),
                "max_sampled_pde_residual": float(vals[:, 2].max()),
                "projected_lambda": float(vals[:, 3].mean()),
            }
        )
    return rows, per_seed


def finite_difference_check(amplitude: float) -> list[dict[str, float]]:
    """Check L psi=0 at fixed random points using coordinate finite differences."""
    rng = np.random.default_rng(8675309)
    x = rng.uniform(0.0, 2.0 * np.pi, size=(128, D))

    def psi_and_flux(points: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        inner = np.cos(points) @ C
        v = np.sin(inner)
        grad_v = np.cos(inner)[:, None] * (-np.sin(points) * C)
        psi = amplitude * np.exp(-v)
        return psi, psi[:, None] * grad_v

    rows: list[dict[str, float]] = []
    for h in (0.08, 0.04, 0.02, 0.01, 0.005):
        psi0, _ = psi_and_flux(x)
        lap_psi = np.zeros(x.shape[0])
        div_flux = np.zeros(x.shape[0])
        for axis in range(D):
            xp = x.copy()
            xm = x.copy()
            xp[:, axis] = (xp[:, axis] + h) % (2.0 * np.pi)
            xm[:, axis] = (xm[:, axis] - h) % (2.0 * np.pi)
            psip, fluxp = psi_and_flux(xp)
            psim, fluxm = psi_and_flux(xm)
            lap_psi += (psip - 2.0 * psi0 + psim) / h**2
            div_flux += (fluxp[:, axis] - fluxm[:, axis]) / (2.0 * h)
        residual = -lap_psi - div_flux
        rows.append(
            {
                "h": h,
                "rms_residual": float(np.sqrt(np.mean(residual**2))),
                "max_residual": float(np.max(np.abs(residual))),
            }
        )
    return rows


def write_csv(name: str, rows: list[dict[str, object]]) -> None:
    with (OUT / name).open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def make_plot(
    rows: list[dict[str, float]], fd_rows: list[dict[str, float]], amplitude: float
) -> None:
    fig, axes = plt.subplots(1, 3, figsize=(15, 4.4))

    x1 = np.linspace(0.0, 2.0 * np.pi, 500)
    base = np.full((x1.size, D), np.pi / 3.0)
    base[:, 0] = x1
    v, _, _ = fields(base)
    for stage, color in zip(
        range(1, 4), ("#d95f02", "#7570b3", "#1b9e77"), strict=True
    ):
        f, _, _ = polynomial(stage, v)
        local_a = float(np.mean(f**2)) ** -0.5
        axes[0].plot(x1, local_a * f, color=color, label=f"stage {stage}")
    axes[0].set(
        xlabel=r"$x_1$ (other $x_i=\pi/3$)",
        ylabel=r"locally scaled $\psi$",
        title="Successive ansatz shapes",
    )
    axes[0].legend()

    stages = np.arange(1, 4)
    rms = np.array([float(row["rms_pde_residual"]) for row in rows])
    axes[1].semilogy(stages, np.maximum(rms, 1e-18), "o-", color="#2c7fb8")
    axes[1].set(
        xticks=stages,
        xlabel="ansatz stage",
        ylabel=r"Sobol RMS of $|L\psi|$",
        title="Analytic residual",
    )

    h = np.array([row["h"] for row in fd_rows])
    r = np.array([row["rms_residual"] for row in fd_rows])
    axes[2].loglog(h, r, "o-", color="#e31a1c", label="finite difference")
    axes[2].loglog(h, r[-1] * (h / h[-1]) ** 2, "--", color="0.4", label=r"$O(h^2)$")
    axes[2].set(xlabel="$h$", ylabel="RMS residual", title="Independent PDE check")
    axes[2].legend()

    fig.suptitle(rf"Final: $\lambda=0$, $\psi={amplitude:.12f}\exp[-V]$")
    fig.tight_layout()
    fig.savefig(OUT / "diagnostics.png", dpi=180)
    plt.close(fig)


def main() -> None:
    bessel_mean, n_terms, last_term = bessel_mean_exp_minus_2v()
    amplitude = bessel_mean**-0.5
    rows, per_seed = sobol_stage_statistics()
    fd_rows = finite_difference_check(amplitude)
    write_csv("candidate_metrics.csv", rows)
    write_csv("finite_difference_residuals.csv", fd_rows)
    make_plot(rows, fd_rows, amplitude)

    exp_seed_means = per_seed[:, 2, 0]
    summary = [
        f"dimension={D}",
        f"sobol_points_per_seed={2**SOBOL_POWER}",
        f"sobol_seeds={','.join(map(str, SEEDS))}",
        f"bessel_mean_exp_minus_2V={bessel_mean:.16g}",
        f"normalization_amplitude={amplitude:.16g}",
        f"bessel_last_harmonic={n_terms}",
        f"bessel_last_term_abs={last_term:.3e}",
        f"sobol_exp_mean={exp_seed_means.mean():.16g}",
        f"sobol_exp_seed_sd={exp_seed_means.std(ddof=1):.3e}",
        f"sobol_minus_bessel={exp_seed_means.mean() - bessel_mean:.3e}",
    ]
    (OUT / "normalization_summary.txt").write_text(
        "\n".join(summary) + "\n", encoding="utf-8"
    )
    print("\n".join(summary))
    print("candidate rows:")
    for row in rows:
        print(row)
    print("finite-difference rows:")
    for row in fd_rows:
        print(row)


if __name__ == "__main__":
    main()
