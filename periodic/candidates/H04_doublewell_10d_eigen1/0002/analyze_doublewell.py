"""Reproducible Rayleigh--Ritz analysis for the separable periodic double well.

The basis is orthonormal for the normalized average (2*pi)^-1 integral:
e_0=1 and e_n=sqrt(2) cos(2*n*x), n>=1.  A cutoff m therefore produces
the even, pi-periodic ground-state Ritz approximation in span(e_0,...,e_m).
"""
from __future__ import annotations

import csv
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from scipy.linalg import eigh
from scipy.special import mathieu_a

OUT = Path(__file__).resolve().parent
A_STRONG = 1.5
A_WEAK = 0.2
N_WEAK = 9
REF_CUTOFF = 80


def hamiltonian(amplitude: float, cutoff: int) -> np.ndarray:
    """Matrix of -d^2/dx^2 + amplitude*cos(2x) in the cosine basis."""
    h = np.diag((2 * np.arange(cutoff + 1)) ** 2).astype(float)
    h[0, 1] = h[1, 0] = amplitude / np.sqrt(2)
    for n in range(1, cutoff):
        h[n, n + 1] = h[n + 1, n] = amplitude / 2
    return h


def ritz_factor(amplitude: float, cutoff: int) -> tuple[float, np.ndarray, float]:
    """Return eigenvalue, normalized coefficients, and residual in a large basis."""
    eigvals, eigvecs = eigh(hamiltonian(amplitude, cutoff))
    coeff = eigvecs[:, 0]
    # Fix an unambiguous positive value at x=0.
    if coeff[0] + np.sqrt(2) * coeff[1:].sum() < 0:
        coeff = -coeff
    embedded = np.zeros(REF_CUTOFF + 1)
    embedded[: cutoff + 1] = coeff
    residual = hamiltonian(amplitude, REF_CUTOFF) @ embedded - eigvals[0] * embedded
    return float(eigvals[0]), coeff, float(np.linalg.norm(residual))


def product_lambda(cutoff: int) -> tuple[float, float, float, np.ndarray, np.ndarray]:
    ls, cs, rs = ritz_factor(A_STRONG, cutoff)
    lw, cw, rw = ritz_factor(A_WEAK, cutoff)
    # Orthogonality of each one-dimensional Ritz residual to its factor means
    # ||(H-Lambda) product_i phi_i||^2 = rs^2 + 9*rw^2.
    return ls + N_WEAK * lw, np.hypot(rs, np.sqrt(N_WEAK) * rw), ls, cs, cw


def coefficients_in_cosine_form(coeff: np.ndarray) -> np.ndarray:
    """Convert e_n coefficients to b_n in b_0+sum b_n cos(2*n*x)."""
    answer = coeff.copy()
    answer[1:] *= np.sqrt(2)
    return answer


def main() -> None:
    reference_lambda, reference_residual, _, _, _ = product_lambda(40)
    rows: list[dict[str, float | int | str]] = [
        {
            "model": "constant (cutoff 0)",
            "cutoff": 0,
            "lambda": 0.0,
            "lambda_error": -reference_lambda,
            "product_residual_l2": float(np.hypot(A_STRONG, np.sqrt(N_WEAK) * A_WEAK) / np.sqrt(2)),
        }
    ]
    for cutoff in (1, 2, 3, 4, 5, 6, 8, 10):
        lam, residual, _, _, _ = product_lambda(cutoff)
        rows.append(
            {
                "model": "Ritz product" if cutoff > 1 else "one harmonic Ritz product",
                "cutoff": cutoff,
                "lambda": lam,
                "lambda_error": lam - reference_lambda,
                "product_residual_l2": residual,
            }
        )

    with (OUT / "convergence.csv").open("w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)

    lam5, res5, _, cstrong5, cweak5 = product_lambda(5)
    bstrong = coefficients_in_cosine_form(cstrong5)
    bweak = coefficients_in_cosine_form(cweak5)
    with (OUT / "factor_coefficients.csv").open("w", newline="") as f:
        writer = csv.writer(f)
        writer.writerow(["n", "strong_b_n_a=1.5", "weak_b_n_a=0.2"])
        for n, (s, w) in enumerate(zip(bstrong, bweak, strict=True)):
            writer.writerow([n, f"{s:.16g}", f"{w:.16g}"])

    q_strong, q_weak = A_STRONG / 2, A_WEAK / 2
    check_strong = float(mathieu_a(0, q_strong))
    check_weak = float(mathieu_a(0, q_weak))
    with (OUT / "summary.txt").open("w") as f:
        f.write(f"Reference cutoff: 40; residual={reference_residual:.3e}\n")
        f.write(f"lambda_strong={check_strong:.16g}\n")
        f.write(f"lambda_weak={check_weak:.16g}\n")
        f.write(f"lambda_total={check_strong + N_WEAK * check_weak:.16g}\n")
        f.write(f"cutoff5_lambda={lam5:.16g}; cutoff5_residual={res5:.3e}\n")
        f.write("Mathieu check minus cutoff-40 values: "
                f"strong={check_strong-ritz_factor(A_STRONG,40)[0]:.3e}, "
                f"weak={check_weak-ritz_factor(A_WEAK,40)[0]:.3e}\n")

    x = np.linspace(0, 2 * np.pi, 1000)
    def evaluate(c: np.ndarray) -> np.ndarray:
        return c[0] + np.sqrt(2) * sum(c[n] * np.cos(2 * n * x) for n in range(1, len(c)))
    fig, axes = plt.subplots(1, 2, figsize=(10, 3.7))
    axes[0].plot(x, evaluate(cstrong5), label=r"$a=1.5$, cutoff 5")
    axes[0].plot(x, evaluate(cweak5), label=r"$a=0.2$, cutoff 5")
    axes[0].set(xlabel=r"$x$", ylabel=r"$\phi_a(x)$", title="Normalized 1D ground-state factors")
    axes[0].legend()
    nonconstant = [r for r in rows if r["cutoff"] > 0]
    axes[1].semilogy([r["cutoff"] for r in nonconstant], [abs(r["lambda_error"]) for r in nonconstant], "o-", label="energy error")
    axes[1].semilogy([r["cutoff"] for r in nonconstant], [r["product_residual_l2"] for r in nonconstant], "s-", label=r"$L^2$ PDE residual")
    axes[1].set(xlabel="Fourier cutoff", ylabel="magnitude", title="Convergence of product ansatz")
    axes[1].legend()
    fig.tight_layout()
    fig.savefig(OUT / "diagnostics.png", dpi=180)


if __name__ == "__main__":
    main()
