"""Reproducible spectral analysis for the separable 10D periodic double well.

All Fourier vectors use the normalized basis exp(i n x), for which a vector
with Euclidean norm one has integral_0^(2 pi) |phi|^2 dx = 2 pi.
"""
from __future__ import annotations

import csv
import json
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from scipy.linalg import eigh
from scipy.special import mathieu_a, mathieu_b

OUT = Path(__file__).resolve().parent
A_STRONG = 1.5
A_WEAK = 0.2
DIM = 10


def hamiltonian(a: float, m: int) -> tuple[np.ndarray, np.ndarray]:
    """Periodic Fourier matrix for -d^2/dx^2 + a cos(2x)."""
    n = np.arange(-m, m + 1)
    h = np.diag(n.astype(float) ** 2)
    for j, nj in enumerate(n):
        for delta in (-2, 2):
            k = np.where(n == nj + delta)[0]
            if k.size:
                h[j, k[0]] = a / 2
    return n, h


def mode(a: float, m: int, which: int) -> tuple[np.ndarray, np.ndarray, float]:
    n, h = hamiltonian(a, m)
    values, vectors = eigh(h)
    vec = vectors[:, which].astype(complex)
    # Ground states are real-even; first excited states are made real-odd.
    if which == 0:
        phase = np.exp(-1j * np.angle(vec[m]))
    else:
        phase = -1j * np.exp(-1j * np.angle(vec[m + 1]))
    vec *= phase
    if np.real(np.sum(vec * np.exp(1j * n * (np.pi / 2)))) < 0:
        vec *= -1
    return n, vec, float(values[which])


def normalize(v: np.ndarray) -> np.ndarray:
    return v / np.linalg.norm(v)


def rayleigh_and_residual(a: float, n: np.ndarray, v: np.ndarray) -> tuple[float, float]:
    _, h = hamiltonian(a, (len(n) - 1) // 2)
    e = float(np.real(np.vdot(v, h @ v)))
    residual = float(np.linalg.norm(h @ v - e * v))
    return e, residual


def embed_coeffs(m: int, entries: dict[int, complex]) -> tuple[np.ndarray, np.ndarray]:
    n = np.arange(-m, m + 1)
    v = np.array([entries.get(int(k), 0.0) for k in n], dtype=complex)
    return n, normalize(v)


def product_metrics(parts: list[tuple[float, np.ndarray, np.ndarray]]) -> tuple[float, float]:
    """Energy and normalized residual of a product of normalized 1D factors."""
    vals = [rayleigh_and_residual(a, n, v) for a, n, v in parts]
    return float(sum(x[0] for x in vals)), float(np.sqrt(sum(x[1] ** 2 for x in vals)))


def real_values(n: np.ndarray, c: np.ndarray, x: np.ndarray) -> np.ndarray:
    y = np.exp(1j * np.outer(x, n)) @ c
    if np.max(np.abs(y.imag)) > 1e-10:
        raise RuntimeError("mode phase was not made real")
    return y.real


def main() -> None:
    # Loop 1: unmodulated free modes.
    n0, sin1 = embed_coeffs(12, {-1: 1j / np.sqrt(2), 1: -1j / np.sqrt(2)})
    _, constant = embed_coeffs(12, {0: 1.0})
    bare_e, bare_r = product_metrics([(A_STRONG, n0, sin1)] + [(A_WEAK, n0, constant)] * 9)

    # Loop 2: first-order perturbative Mathieu dressing.
    # Ground: 1 - a/4 cos(2x); first odd mode: sin(x) - a/16 sin(3x).
    _, strong_odd_pt = embed_coeffs(12, {
        -1: 1j / np.sqrt(2), 1: -1j / np.sqrt(2),
        -3: 1j * (-A_STRONG / 16) / np.sqrt(2),
        3: -1j * (-A_STRONG / 16) / np.sqrt(2),
    })
    _, weak_ground_pt = embed_coeffs(12, {
        0: 1.0, -2: -A_WEAK / 8, 2: -A_WEAK / 8,
    })
    pt_e, pt_r = product_metrics([(A_STRONG, n0, strong_odd_pt)] + [(A_WEAK, n0, weak_ground_pt)] * 9)

    # Loop 3: converged Fourier realization of the exact Mathieu product.
    m_final = 30
    ns, strong_odd, e_strong_odd = mode(A_STRONG, m_final, 1)
    nw, weak_ground, e_weak_ground = mode(A_WEAK, m_final, 0)
    exact_e, exact_r = product_metrics([(A_STRONG, ns, strong_odd)] + [(A_WEAK, nw, weak_ground)] * 9)
    _, _strong_ground, e_strong_ground = mode(A_STRONG, m_final, 0)
    _, _weak_odd, e_weak_odd = mode(A_WEAK, m_final, 1)

    # Demonstrate the coordinate-selection decision by comparing excitation gaps.
    gap_strong = e_strong_odd - e_strong_ground
    gap_weak = e_weak_odd - e_weak_ground

    conv_rows = []
    for m in range(3, 31):
        _, _, es1 = mode(A_STRONG, m, 1)
        _, _, ew0 = mode(A_WEAK, m, 0)
        conv_rows.append((m, es1 + 9 * ew0))
    with (OUT / "convergence.csv").open("w", newline="") as f:
        writer = csv.writer(f)
        writer.writerow(["fourier_cutoff_M", "lambda_second"])
        writer.writerows(conv_rows)

    # Cross-check the standard Mathieu characteristic-value convention q=a/2.
    scipy_e = float(mathieu_b(1, A_STRONG / 2) + 9 * mathieu_a(0, A_WEAK / 2))
    scipy_error = abs(scipy_e - exact_e)

    # Report the material Fourier coefficients, using real trigonometric functions.
    coeff_rows = []
    for label, n, c, parity in [
        ("strong_first_odd", ns, strong_odd, "sin"),
        ("weak_ground_even", nw, weak_ground, "cos"),
    ]:
        for k in range(13):
            if parity == "cos":
                value = c[n == 0][0].real if k == 0 else 2 * c[n == k][0].real
                if abs(value) > 1e-12:
                    coeff_rows.append([label, f"cos({k}x)", value])
            elif k > 0:
                # With our phase convention, c_k=-i * B_k/2 for B_k sin(kx).
                value = 2j * c[n == k][0]
                if abs(value.real) > 1e-12:
                    coeff_rows.append([label, f"sin({k}x)", value.real])
    with (OUT / "fourier_coefficients.csv").open("w", newline="") as f:
        writer = csv.writer(f)
        writer.writerow(["mode", "term", "coefficient"])
        writer.writerows(coeff_rows)

    diagnostics = {
        "fourier_convention": "phi=sum_n c_n exp(i n x), sum|c_n|^2=1, hence integral phi^2=2pi",
        "candidate_bare": {"rayleigh_energy": bare_e, "relative_residual": bare_r},
        "candidate_first_order": {"rayleigh_energy": pt_e, "relative_residual": pt_r},
        "candidate_mathieu_fourier": {
            "lambda_second": exact_e,
            "relative_residual": exact_r,
            "strong_ground_energy": e_strong_ground,
            "strong_first_odd_energy": e_strong_odd,
            "weak_ground_energy": e_weak_ground,
            "weak_first_odd_energy": e_weak_odd,
            "strong_excitation_gap": gap_strong,
            "weak_excitation_gap": gap_weak,
            "scipy_characteristic_value_crosscheck": scipy_e,
            "crosscheck_absolute_error": scipy_error,
        },
    }
    (OUT / "diagnostics.json").write_text(json.dumps(diagnostics, indent=2) + "\n")

    x = np.linspace(0, 2 * np.pi, 1000)
    fig, axes = plt.subplots(1, 2, figsize=(11, 4.2), constrained_layout=True)
    axes[0].plot(x, A_STRONG * np.cos(2 * x), label=r"$1.5\cos(2x)$", color="0.45")
    axes[0].plot(x, real_values(ns, strong_odd, x), label=r"$\phi_{1,1.5}(x)$")
    axes[0].set(title="Strong-coordinate first excited factor", xlabel="x", ylabel="value")
    axes[0].legend()
    axes[1].plot(x, A_WEAK * np.cos(2 * x), label=r"$0.2\cos(2x)$", color="0.45")
    axes[1].plot(x, real_values(nw, weak_ground, x), label=r"$\phi_{0,0.2}(x)$")
    axes[1].set(title="Weak-coordinate ground factor", xlabel="x", ylabel="value")
    axes[1].legend()
    fig.suptitle(rf"Product ansatz: $\lambda_2={exact_e:.12f}$; Fourier cutoff $M={m_final}$")
    fig.savefig(OUT / "one_dimensional_factors.png", dpi=180)
    plt.close(fig)

    ms = np.array([r[0] for r in conv_rows])
    es = np.array([r[1] for r in conv_rows])
    fig, ax = plt.subplots(figsize=(6.2, 4.0), constrained_layout=True)
    ax.semilogy(ms, np.maximum(np.abs(es - exact_e), 1e-16), marker="o")
    ax.set(xlabel="Fourier cutoff M", ylabel=r"$|\lambda_2(M)-\lambda_2(30)|$",
           title="Spectral convergence of the Mathieu product")
    fig.savefig(OUT / "convergence.png", dpi=180)
    plt.close(fig)


if __name__ == "__main__":
    main()
