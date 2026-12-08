"""Reproducible spectral checks for the separable 10-D Mathieu problem.

The three passes are: Fourier Rayleigh--Ritz at increasing cutoffs,
independent periodic finite differences, and Mathieu characteristic values.
"""

from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from scipy.linalg import eigh
from scipy.special import mathieu_a, mathieu_b

OUT = Path(__file__).resolve().parent
A_STRONG, A_WEAK = 1.5, 0.2


def fourier_hamiltonian(amplitude: float, cutoff: int) -> tuple[np.ndarray, np.ndarray]:
    """Matrix of -d^2/dx^2+a cos(2x) in exp(i n x), |n|<=cutoff."""
    modes = np.arange(-cutoff, cutoff + 1)
    hamiltonian = np.diag(modes.astype(float) ** 2)
    for col, n in enumerate(modes):
        for target in (n - 2, n + 2):
            where = np.flatnonzero(modes == target)
            if where.size:
                hamiltonian[where[0], col] += amplitude / 2
    return modes, hamiltonian


def fourier_spectrum(
    amplitude: float, cutoff: int
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    modes, hamiltonian = fourier_hamiltonian(amplitude, cutoff)
    values, vectors = eigh(hamiltonian)
    return modes, values, vectors


def fd_spectrum(amplitude: float, points: int) -> np.ndarray:
    """Independent second-order periodic finite-difference spectrum."""
    x = 2 * np.pi * np.arange(points) / points
    h = 2 * np.pi / points
    diagonal = 2 / h**2 + amplitude * np.cos(2 * x)
    matrix = np.diag(diagonal)
    matrix += np.diag(np.full(points - 1, -1 / h**2), 1)
    matrix += np.diag(np.full(points - 1, -1 / h**2), -1)
    matrix[0, -1] = matrix[-1, 0] = -1 / h**2
    return eigh(matrix, eigvals_only=True)


def boundary_residual(
    amplitude: float, cutoff: int, value: float, vector: np.ndarray
) -> float:
    """L2 residual after embedding the truncated Fourier vector in the full basis."""
    modes, hamiltonian = fourier_hamiltonian(amplitude, cutoff + 2)
    embedded = np.zeros(len(modes), dtype=complex)
    embedded[2:-2] = vector
    residual = hamiltonian @ embedded - value * embedded
    return float(np.linalg.norm(residual))


def normalized_real_profile(
    modes: np.ndarray, vector: np.ndarray, x: np.ndarray
) -> np.ndarray:
    values = np.exp(1j * np.outer(x, modes)) @ vector
    # Fourier eigenvectors may carry an arbitrary complex phase (the odd state is
    # often purely imaginary); rotate it before dropping numerical roundoff.
    reference = values[np.argmax(np.abs(values))]
    values = np.real_if_close(values * np.exp(-1j * np.angle(reference)), tol=1000).real
    if values[np.argmax(np.abs(values))] < 0:
        values = -values
    return values


def main() -> None:
    # Pass 1: Galerkin convergence, also revealing the candidate ordering.
    cutoffs = np.array([4, 6, 8, 10, 12, 16])
    rows = []
    for cutoff in cutoffs:
        _m_s, e_s, v_s = fourier_spectrum(A_STRONG, cutoff)
        _m_w, e_w, v_w = fourier_spectrum(A_WEAK, cutoff)
        e_ground = e_s[0] + 9 * e_w[0]
        e_strong_excited = e_s[1] + 9 * e_w[0]
        e_weak_excited = e_s[0] + e_w[1] + 8 * e_w[0]
        residual_strong = np.hypot(
            boundary_residual(A_STRONG, cutoff, e_s[1], v_s[:, 1]),
            3 * boundary_residual(A_WEAK, cutoff, e_w[0], v_w[:, 0]),
        )
        residual_weak = np.hypot(
            boundary_residual(A_STRONG, cutoff, e_s[0], v_s[:, 0]),
            np.hypot(
                2 * np.sqrt(2) * boundary_residual(A_WEAK, cutoff, e_w[0], v_w[:, 0]),
                boundary_residual(A_WEAK, cutoff, e_w[1], v_w[:, 1]),
            ),
        )
        rows.append(
            (
                cutoff,
                e_s[0],
                e_s[1],
                e_w[0],
                e_w[1],
                e_ground,
                e_weak_excited,
                e_strong_excited,
                residual_weak,
                residual_strong,
            )
        )
    table = np.array(rows)

    # Pass 2: finite differences, a discretization with different error structure.
    fd_rows = []
    for points in (128, 256, 512, 1024):
        s = fd_spectrum(A_STRONG, points)
        w = fd_spectrum(A_WEAK, points)
        fd_rows.append(
            (points, s[0] + 9 * w[0], s[0] + w[1] + 8 * w[0], s[1] + 9 * w[0])
        )
    fd_table = np.array(fd_rows)

    # Pass 3: exact special-function characteristic values for y''+(E-a cos2x)y=0.
    exact_s = np.array([mathieu_a(0, A_STRONG / 2), mathieu_b(1, A_STRONG / 2)])
    exact_w = np.array([mathieu_a(0, A_WEAK / 2), mathieu_b(1, A_WEAK / 2)])
    exact_ground = exact_s[0] + 9 * exact_w[0]
    exact_weak = exact_s[0] + exact_w[1] + 8 * exact_w[0]
    exact_strong = exact_s[1] + 9 * exact_w[0]

    header = (
        "cutoff eS0 eS1 eW0 eW1 lambda_ground lambda_weak_exc "
        "lambda_strong_exc weak_candidate_residual strong_candidate_residual"
    )
    np.savetxt(OUT / "fourier_convergence.txt", table, header=header, fmt="%.14g")
    np.savetxt(
        OUT / "finite_difference_convergence.txt",
        fd_table,
        header="points lambda_ground lambda_weak_exc lambda_strong_exc",
        fmt="%.14g",
    )
    (OUT / "mathieu_values.txt").write_text(
        "quantity value\n"
        f"a0(q=0.75) {exact_s[0]:.15g}\n"
        f"b1(q=0.75) {exact_s[1]:.15g}\n"
        f"a0(q=0.10) {exact_w[0]:.15g}\n"
        f"b1(q=0.10) {exact_w[1]:.15g}\n"
        f"lambda_1 {exact_ground:.15g}\n"
        f"lambda_2_selected_strong_excitation {exact_strong:.15g}\n"
        f"weak_coordinate_excitation {exact_weak:.15g}\n"
        f"weak_gap {exact_w[1] - exact_w[0]:.15g}\n"
        f"strong_gap {exact_s[1] - exact_s[0]:.15g}\n"
    )
    (OUT / "candidate_comparison.txt").write_text(
        "candidate eigenvalue above_ground multiplicity decision\n"
        f"all_ground {exact_ground:.15g} 0 1 reject_ground_state\n"
        f"excite_x1_strong {exact_strong:.15g} {exact_strong - exact_ground:.15g} 1 SELECTED\n"
        f"excite_one_weak_coordinate {exact_weak:.15g} {exact_weak - exact_ground:.15g} 9 reject_higher\n"
    )

    # Diagnostic: convergence and the two competing one-coordinate excitations.
    fig, ax = plt.subplots(figsize=(7.2, 4.4), layout="constrained")
    ax.semilogy(
        cutoffs,
        np.abs(table[:, 6] - exact_weak),
        "o-",
        label="weak-coordinate candidate",
    )
    ax.semilogy(
        cutoffs,
        np.abs(table[:, 7] - exact_strong),
        "s-",
        label="strong-coordinate candidate",
    )
    ax.semilogy(cutoffs, table[:, 9], "^-", label="selected-product PDE residual bound")
    ax.set_xlabel("Fourier cutoff K")
    ax.set_ylabel("absolute error / residual")
    ax.set_title("Fourier Rayleigh--Ritz convergence")
    ax.grid(True, which="both", alpha=0.3)
    ax.legend()
    fig.savefig(OUT / "convergence.png", dpi=180)
    plt.close(fig)

    # Plot the Fourier representatives used as a numerical realization of ce_0 and se_1.
    modes_s, _values_s, vectors_s = fourier_spectrum(A_STRONG, 16)
    modes_w, _values_w, vectors_w = fourier_spectrum(A_WEAK, 16)
    x = np.linspace(0, 2 * np.pi, 1001)
    fig, ax = plt.subplots(figsize=(7.2, 4.4), layout="constrained")
    ax.plot(
        x,
        normalized_real_profile(modes_s, vectors_s[:, 0], x),
        label=r"$\widehat{\mathrm{ce}}_0(x;0.75)$",
    )
    ax.plot(
        x,
        normalized_real_profile(modes_w, vectors_w[:, 0], x),
        label=r"$\widehat{\mathrm{ce}}_0(x;0.10)$",
    )
    ax.plot(
        x,
        normalized_real_profile(modes_s, vectors_s[:, 1], x),
        label=r"$\widehat{\mathrm{se}}_1(x;0.75)$",
    )
    ax.set(
        xlabel=r"$x$",
        ylabel="mean-square normalized 1-D factor",
        title=r"Factors in $\psi_2=\widehat{se}_1(x_1;0.75)\prod_{i=2}^{10}\widehat{ce}_0(x_i;0.10)$",
    )
    ax.set_xlim(0, 2 * np.pi)
    ax.grid(True, alpha=0.3)
    ax.legend(fontsize=8)
    fig.savefig(OUT / "one_dimensional_factors.png", dpi=180)
    plt.close(fig)

    print(f"lambda_1 = {exact_ground:.15g}")
    print(f"weak-coordinate excitation = {exact_weak:.15g}")
    print(f"selected strong-coordinate excitation = {exact_strong:.15g}")
    print(
        f"weak gap = {exact_w[1] - exact_w[0]:.15g}; strong gap = {exact_s[1] - exact_s[0]:.15g}"
    )
    print(
        f"K=16 target error = {abs(table[-1, 7] - exact_strong):.3e}; residual = {table[-1, 9]:.3e}"
    )


if __name__ == "__main__":
    main()
