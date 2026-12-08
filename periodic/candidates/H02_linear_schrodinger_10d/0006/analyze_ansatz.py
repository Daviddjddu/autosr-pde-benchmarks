"""Reproducible spectral assessment of separable ansatzes for problem.md.

For -u'' + a cos(x) u = e u on [0, 2 pi], use a complex Fourier basis
exp(i n x).  The d-dimensional ground state is the product of the 1-D
ground states and its eigenvalue is the sum of their eigenvalues.
"""

from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.linalg import eigh
from scipy.special import mathieu_a

OUT = Path(__file__).resolve().parent
A = np.array(
    [
        0.162944737278636,
        0.181158387415124,
        0.025397363258701,
        0.182675171227804,
        0.126471849245082,
        0.019508080999882,
        0.055699643773410,
        0.109376303840997,
        0.191501367086860,
        0.192977707039855,
    ]
)
MS = [0, 1, 2, 3, 4, 6, 8, 12, 16]
M_REF = 32


def hamiltonian(a: float, m: int) -> tuple[np.ndarray, np.ndarray]:
    """Fourier matrix and integer modes for one periodic coordinate."""
    n = np.arange(-m, m + 1)
    h = np.diag(n.astype(float) ** 2)
    h += np.diag(np.full(2 * m, a / 2), 1)
    h += np.diag(np.full(2 * m, a / 2), -1)
    return h, n


def ground(a: float, m: int) -> tuple[float, np.ndarray, np.ndarray]:
    """Lowest Galerkin eigenpair, normalized so mean(|u|^2)=1."""
    h, n = hamiltonian(a, m)
    vals, vecs = eigh(h)
    c = vecs[:, 0]
    # Fix an unambiguous positive constant Fourier coefficient.
    if c[m] < 0:
        c *= -1
    return float(vals[0]), c, n


def residual_norm(a: float, e: float, c: np.ndarray, n: np.ndarray) -> float:
    """L2(mean) residual of the truncated Fourier function in the full PDE."""
    m = int(np.max(np.abs(n)))
    nwide = np.arange(-(m + 1), m + 2)
    cwide = np.zeros(nwide.size)
    cwide[1:-1] = c
    # Applying the potential adds coefficients outside the trial subspace.
    r = (nwide.astype(float) ** 2 - e) * cwide
    r[1:] += a / 2 * cwide[:-1]
    r[:-1] += a / 2 * cwide[1:]
    return float(np.linalg.norm(r))


def real_value(c: np.ndarray, n: np.ndarray, x: np.ndarray) -> np.ndarray:
    return np.real(np.exp(1j * np.outer(x, n)) @ c)


def run() -> None:
    ref_e = np.array([ground(a, M_REF)[0] for a in A])
    exact_e = np.array([mathieu_a(0, 2 * a) / 4 for a in A])
    assert np.max(np.abs(ref_e - exact_e)) < 1e-13
    ref_lambda = float(ref_e.sum())

    rows = []
    for m in MS:
        es, rs = [], []
        for a in A:
            e, c, n = ground(a, m)
            es.append(e)
            rs.append(residual_norm(a, e, c, n))
        es = np.array(es)
        rs = np.array(rs)
        rows.append(
            {
                "fourier_cutoff_M": m,
                "parameters_per_coordinate": 2 * m + 1,
                "lambda": es.sum(),
                "lambda_error_vs_M32": es.sum() - ref_lambda,
                "max_1d_eigenvalue_error": np.max(np.abs(es - ref_e)),
                "d_dim_relative_residual": np.sqrt(np.sum(rs**2)),
            }
        )
    convergence = pd.DataFrame(rows)
    convergence.to_csv(OUT / "convergence.csv", index=False, float_format="%.16g")

    one_d = pd.DataFrame(
        {
            "coordinate": np.arange(1, 11),
            "a_i": A,
            "epsilon_i_exact": exact_e,
            "q_i_for_Mathieu": 2 * A,
        }
    )
    one_d.to_csv(
        OUT / "one_dimensional_eigenpairs.csv", index=False, float_format="%.16g"
    )

    # M=1 has a compact fully explicit coefficient form. Evaluate it separately
    # from the more naive perturbative f=1-a cos(x) candidate.
    s = np.sqrt(1 + 2 * A**2)
    b = -2 * A / (1 + s)
    e_m1_closed = (1 - s) / 2
    naive_e_rayleigh = -(A**2) / (2 * (1 + A**2 / 2))
    naive_residuals = []
    for a in A:
        norm = np.sqrt(1 + a**2 / 2)
        naive_c = np.array([-a / (2 * norm), 1 / norm, -a / (2 * norm)])
        naive_n = np.array([-1, 0, 1])
        naive_e = -(a**2) / (2 * (1 + a**2 / 2))
        naive_residuals.append(residual_norm(a, naive_e, naive_c, naive_n))
    candidate_rows = [
        {
            "candidate": "constant product",
            "lambda": 0.0,
            "lambda_error_vs_exact": -ref_lambda,
            "d_dim_relative_residual": np.sqrt(np.sum(A**2) / 2),
        },
        {
            "candidate": "first-order perturbative product",
            "lambda": naive_e_rayleigh.sum(),
            "lambda_error_vs_exact": naive_e_rayleigh.sum() - ref_lambda,
            "d_dim_relative_residual": np.sqrt(np.sum(np.array(naive_residuals) ** 2)),
        },
        {
            "candidate": "M=1 explicit Fourier-Galerkin product",
            "lambda": e_m1_closed.sum(),
            "lambda_error_vs_exact": e_m1_closed.sum() - ref_lambda,
            "d_dim_relative_residual": float(
                convergence.loc[
                    convergence.fourier_cutoff_M == 1, "d_dim_relative_residual"
                ].iloc[0]
            ),
        },
        {
            "candidate": "M=2 Fourier-Galerkin product",
            "lambda": float(
                convergence.loc[convergence.fourier_cutoff_M == 2, "lambda"].iloc[0]
            ),
            "lambda_error_vs_exact": float(
                convergence.loc[
                    convergence.fourier_cutoff_M == 2, "lambda_error_vs_M32"
                ].iloc[0]
            ),
            "d_dim_relative_residual": float(
                convergence.loc[
                    convergence.fourier_cutoff_M == 2, "d_dim_relative_residual"
                ].iloc[0]
            ),
        },
        {
            "candidate": "exact normalized Mathieu product",
            "lambda": ref_lambda,
            "lambda_error_vs_exact": 0.0,
            "d_dim_relative_residual": 0.0,
        },
    ]
    candidates = pd.DataFrame(candidate_rows)
    candidates.to_csv(
        OUT / "candidate_comparison.csv", index=False, float_format="%.16g"
    )
    pd.DataFrame({"a_i": A, "M1_cosine_coefficient_b_i": b}).to_csv(
        OUT / "m1_coefficients.csv", index=False, float_format="%.16g"
    )

    fig, ax = plt.subplots(figsize=(7.2, 4.5))
    positive = convergence[convergence.fourier_cutoff_M > 0]
    ax.semilogy(
        positive.fourier_cutoff_M,
        np.abs(positive.lambda_error_vs_M32),
        "o-",
        label="|lambda_M - lambda_M32|",
    )
    ax.semilogy(
        positive.fourier_cutoff_M,
        positive.d_dim_relative_residual,
        "s-",
        label="relative PDE residual",
    )
    ax.set(
        xlabel="Fourier cutoff M",
        ylabel="dimensionless error / residual",
        title="Separable Fourier-Galerkin convergence",
    )
    ax.grid(True, which="both", alpha=0.3)
    ax.legend()
    fig.tight_layout()
    fig.savefig(OUT / "convergence.png", dpi=180)
    plt.close(fig)

    x = np.linspace(0, 2 * np.pi, 600)
    fig, ax = plt.subplots(figsize=(7.2, 4.5))
    for index, label in [(0, "a_1 = 0.163"), (9, "a_10 = 0.193")]:
        e, c, n = ground(A[index], M_REF)
        ax.plot(x, real_value(c, n, x), label=f"exact Fourier/Mathieu, {label}")
        norm = np.sqrt(1 + b[index] ** 2 / 2)
        ax.plot(x, (1 + b[index] * np.cos(x)) / norm, "--", label=f"M=1, {label}")
    ax.set(
        xlabel="x_i",
        ylabel="normalized u_i(x_i)",
        title=f"Ground-state factors; exact lambda = {ref_lambda:.12f}",
    )
    ax.grid(True, alpha=0.3)
    ax.legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(OUT / "factor_comparison.png", dpi=180)
    plt.close(fig)

    print(f"exact_lambda={ref_lambda:.16f}")
    print(candidates.to_string(index=False))
    print("max |Mathieu_a/4 - M32|:", np.max(np.abs(exact_e - ref_e)))


if __name__ == "__main__":
    run()
