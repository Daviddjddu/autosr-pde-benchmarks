"""Reproducible analysis of the separable 10-D periodic ground state.

The script tests three independent formulations:
1. second-order weak-potential perturbation theory;
2. a real Fourier/Galerkin truncation of each 1-D operator;
3. the Mathieu-characteristic-value identity.

It also produces numerical diagnostics and a parity plot comparing the
Galerkin and Mathieu evaluations for all ten coordinate contributions.
"""

from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from scipy.linalg import eigh_tridiagonal
from scipy.special import mathieu_a

A = np.array([
    0.162944737278636, 0.181158387415124, 0.025397363258701,
    0.182675171227804, 0.126471849245082, 0.019508080999882,
    0.055699643773410, 0.109376303840997, 0.191501367086860,
    0.192977707039855,
])
OUT = Path(__file__).resolve().parent


def ground_fourier(a: float, n_max: int) -> float:
    """Lowest eigenvalue using modes exp(i*n*x), -n_max <= n <= n_max."""
    n = np.arange(-n_max, n_max + 1, dtype=float)
    diagonal = n**2
    off_diagonal = np.full(2 * n_max, a / 2)
    return float(eigh_tridiagonal(diagonal, off_diagonal,
                                  select="i", select_range=(0, 0),
                                  check_finite=True)[0][0])


def fourier_ground_state(a: float, n_max: int) -> tuple[float, np.ndarray]:
    """Return the Fourier ground energy and normalized coefficients."""
    n = np.arange(-n_max, n_max + 1, dtype=float)
    energy, coefficients = eigh_tridiagonal(
        n**2, np.full(2 * n_max, a / 2), select="i", select_range=(0, 0)
    )
    return float(energy[0]), coefficients[:, 0]


def spectral_diagnostic(a: float, n_max: int = 8) -> tuple[float, float]:
    """Return 1-D normalized L2 error and max pointwise equation residual."""
    energy, coefficient = fourier_ground_state(a, n_max)
    modes = np.arange(-n_max, n_max + 1)
    grid = 2 * np.pi * np.arange(256) / 256
    phase = np.exp(1j * np.outer(grid, modes))
    u = phase @ coefficient
    minus_u_xx = phase @ (modes**2 * coefficient)
    residual = minus_u_xx + a * np.cos(grid) * u - energy * u
    mean_u_squared = float(np.mean(np.abs(u) ** 2))
    return abs(mean_u_squared - 1), float(np.max(np.abs(residual)))


def main() -> None:
    exact = mathieu_a(0, 2 * A) / 4
    perturbative = -A**2 / 2
    truncations = (1, 2, 4, 8, 12, 20)
    rows = []
    for n_max in truncations:
        value = np.array([ground_fourier(a, n_max) for a in A])
        rows.append((n_max, value.sum(), np.max(np.abs(value - exact))))
    norm_errors, residuals = zip(*(spectral_diagnostic(a) for a in A))

    with (OUT / "convergence.csv").open("w", encoding="utf-8") as f:
        f.write("n_max,lambda_sum,max_coordinate_abs_error\n")
        for n_max, total, error in rows:
            f.write(f"{n_max},{total:.16g},{error:.3e}\n")

    with (OUT / "coordinate_energies.csv").open("w", encoding="utf-8") as f:
        f.write("i,a_i,mathieu_epsilon,perturbative_epsilon,perturbative_error\n")
        for i, (a, e, p) in enumerate(zip(A, exact, perturbative), start=1):
            f.write(f"{i},{a:.16g},{e:.16g},{p:.16g},{p-e:.3e}\n")

    fig, ax = plt.subplots(figsize=(6, 5))
    fourier8 = np.array([ground_fourier(a, 8) for a in A])
    lower = min(exact.min(), fourier8.min()) * 1.05
    upper = max(exact.max(), fourier8.max()) * 0.95
    ax.plot([lower, upper], [lower, upper], "k--", lw=1, label="identity")
    ax.scatter(exact, fourier8, color="#1769aa", zorder=3)
    for i, (x, y) in enumerate(zip(exact, fourier8), start=1):
        ax.annotate(str(i), (x, y), xytext=(4, 3), textcoords="offset points")
    ax.set(xlabel="Mathieu $\\epsilon_i=\\mathrm{a}_0(2a_i)/4$",
           ylabel="Fourier/Galerkin $\\epsilon_i$ (N=8)",
           title=("Separable ground-state energies\n"
                  "$\\lambda_1=\\sum_i\\mathrm{a}_0(2a_i)/4="
                  f"{exact.sum():.12f}$"))
    ax.legend(loc="best")
    fig.tight_layout()
    fig.savefig(OUT / "mathieu_fourier_parity.png", dpi=180)

    fig, ax = plt.subplots(figsize=(6, 4))
    ns = np.array([row[0] for row in rows])
    errors = np.array([row[2] for row in rows])
    ax.semilogy(ns, errors, "o-", color="#1769aa")
    ax.set(xlabel="Fourier cutoff $N$", ylabel="maximum $|\\epsilon_i^{(N)}-\\epsilon_i|$",
           title="Galerkin convergence to Mathieu values")
    ax.grid(True, which="both", alpha=0.3)
    fig.tight_layout()
    fig.savefig(OUT / "fourier_convergence.png", dpi=180)

    print(f"Mathieu total ground eigenvalue: {exact.sum():.16f}")
    print(f"Second-order perturbation total:  {perturbative.sum():.16f}")
    print(f"Perturbation total error:        {(perturbative.sum()-exact.sum()):.3e}")
    print(f"N=8 max 1-D normalization error: {max(norm_errors):.3e}")
    print(f"N=8 max 1-D grid residual:      {max(residuals):.3e}")
    for n_max, total, error in rows:
        print(f"N={n_max:2d}: total={total:.16f}, max coordinate error={error:.3e}")


if __name__ == "__main__":
    main()
