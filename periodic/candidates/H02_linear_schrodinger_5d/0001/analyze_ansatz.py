"""Evaluate progressively refined ansatzes for the 5D periodic eigenproblem.

All cosine expansions use the mean-orthonormal basis
phi_0(x)=1, phi_n(x)=sqrt(2)*cos(n*x), n>=1, so ||g||_2=1
is equivalent to (2*pi)^(-1) integral u(x)^2 dx=1.
"""

from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.linalg import eigh
from scipy.optimize import minimize_scalar
from scipy.special import iv, mathieu_a

OUT = Path(__file__).resolve().parent
A = np.array(
    [
        0.162944737278636,
        0.181158387415124,
        0.025397363258701,
        0.182675171227804,
        0.126471849245082,
    ]
)


def hamiltonian(a: float, nmax: int) -> np.ndarray:
    """Cosine-sector matrix of -d^2/dx^2 + a*cos(x)."""
    h = np.diag(np.arange(nmax + 1, dtype=float) ** 2)
    h[0, 1] = h[1, 0] = a / np.sqrt(2.0)
    for n in range(1, nmax):
        h[n, n + 1] = h[n + 1, n] = a / 2.0
    return h


def ground_coefficients(a: float, nmax: int) -> tuple[float, np.ndarray]:
    # The divide-and-conquer full solve is more accurate for the small negative
    # ground eigenvalue than an index-selected solve of this scale-separated matrix.
    vals, vecs = eigh(hamiltonian(a, nmax), driver="evd")
    g = vecs[:, 0]
    if g[0] < 0:
        g = -g
    return float(vals[0]), g


def exp_coefficients(b: float, nmax: int) -> np.ndarray:
    """Coefficients of exp(-b*cos(x))/sqrt(I0(2*b))."""
    g = np.empty(nmax + 1)
    scale = np.sqrt(iv(0, 2.0 * b))
    g[0] = iv(0, b) / scale
    n = np.arange(1, nmax + 1)
    g[1:] = np.sqrt(2.0) * (-1.0) ** n * iv(n, b) / scale
    return g


def rayleigh_and_residual(a: float, g: np.ndarray, eval_nmax: int = 50) -> tuple[float, float]:
    """Rayleigh quotient and full spectral residual for finite/support-decaying g."""
    padded = np.zeros(eval_nmax + 1)
    padded[: min(len(g), len(padded))] = g[: min(len(g), len(padded))]
    padded /= np.linalg.norm(padded)
    h = hamiltonian(a, eval_nmax)
    mu = float(padded @ h @ padded)
    residual = float(np.linalg.norm(h @ padded - mu * padded))
    return mu, residual


def optimize_exponential(a: float) -> tuple[float, np.ndarray, float, float]:
    def objective(b: float) -> float:
        g = exp_coefficients(b, 50)
        return rayleigh_and_residual(a, g)[0]

    fit = minimize_scalar(objective, bounds=(0.0, 0.5), method="bounded", options={"xatol": 1e-14})
    b = float(fit.x)
    g = exp_coefficients(b, 50)
    mu, residual = rayleigh_and_residual(a, g)
    return b, g, mu, residual


def optimize_exponential_residual(a: float) -> tuple[float, np.ndarray, float, float]:
    """Fit the same exponential by residual norm instead of energy."""
    def objective(b: float) -> float:
        g = exp_coefficients(b, 50)
        return rayleigh_and_residual(a, g)[1]

    fit = minimize_scalar(objective, bounds=(0.0, 0.5), method="bounded", options={"xatol": 1e-14})
    b = float(fit.x)
    g = exp_coefficients(b, 50)
    mu, residual = rayleigh_and_residual(a, g)
    return b, g, mu, residual


def product_metrics(one_d: list[tuple[float, float]]) -> tuple[float, float]:
    """Product-state eigenvalue and residual from 1D (Rayleigh,residual) pairs."""
    return sum(v[0] for v in one_d), float(np.sqrt(sum(v[1] ** 2 for v in one_d)))


def main() -> None:
    # High-order spectral reference, independently cross-checked against Mathieu a_0.
    refs = [ground_coefficients(a, 50) for a in A]
    ref_lambdas = np.array([item[0] for item in refs])
    mathieu_lambdas = np.array([mathieu_a(0, 2.0 * a) / 4.0 for a in A])
    crosscheck_error = float(np.max(np.abs(ref_lambdas - mathieu_lambdas)))
    print("spectral 1D eigenvalues:", ref_lambdas)
    print("Mathieu 1D eigenvalues:", mathieu_lambdas)
    print("Mathieu cross-check error:", crosscheck_error)
    if crosscheck_error > 1e-10:
        raise AssertionError("spectral and Mathieu eigenvalues disagree")
    lambda_ref = float(ref_lambdas.sum())

    rows: list[dict[str, float | str]] = []

    # Iteration 1: first-order perturbative product u_i proportional to 1-a_i*cos(x_i).
    first_order = []
    for a in A:
        g = np.array([1.0, -a / np.sqrt(2.0)])
        g /= np.linalg.norm(g)
        first_order.append(rayleigh_and_residual(a, g))
    mu, residual = product_metrics(first_order)
    rows.append(
        {
            "iteration": "1: perturbative product",
            "lambda": mu,
            "eigenvalue_error": mu - lambda_ref,
            "residual_L2_mean": residual,
        }
    )

    # Iteration 2: positivity-preserving exponential factors; b_i fit by Rayleigh minimization.
    exp_fits = [optimize_exponential(a) for a in A]
    residual_exp_fits = [optimize_exponential_residual(a) for a in A]
    exp_pairs = [(fit[2], fit[3]) for fit in exp_fits]
    mu, residual = product_metrics(exp_pairs)
    rows.append(
        {
            "iteration": "2: optimized exponential product",
            "lambda": mu,
            "eigenvalue_error": mu - lambda_ref,
            "residual_L2_mean": residual,
        }
    )

    # Same symbolic exponential family under a residual-norm fitting objective.
    residual_exp_pairs = [(fit[2], fit[3]) for fit in residual_exp_fits]
    residual_mu, residual_norm = product_metrics(residual_exp_pairs)
    pd.DataFrame(
        [
            {
                "objective": "Rayleigh quotient",
                "lambda": mu,
                "eigenvalue_error": mu - lambda_ref,
                "residual_L2_mean": residual,
            },
            {
                "objective": "residual norm",
                "lambda": residual_mu,
                "eigenvalue_error": residual_mu - lambda_ref,
                "residual_L2_mean": residual_norm,
            },
        ]
    ).to_csv(OUT / "exponential_fit_objectives.csv", index=False)

    # Iteration 3: four-mode (n=0..3) Rayleigh-Ritz product.
    four_mode = []
    four_coeffs = []
    for a in A:
        mu_i, g = ground_coefficients(a, 3)
        mu_check, residual_i = rayleigh_and_residual(a, g)
        if abs(mu_i - mu_check) > 2e-15:
            raise AssertionError("inconsistent Rayleigh quotient")
        four_mode.append((mu_i, residual_i))
        four_coeffs.append(g)
    mu, residual = product_metrics(four_mode)
    rows.append(
        {
            "iteration": "3: four-mode Fourier product",
            "lambda": mu,
            "eigenvalue_error": mu - lambda_ref,
            "residual_L2_mean": residual,
        }
    )

    # Final exact Mathieu product.
    rows.append(
        {
            "iteration": "final: Mathieu product",
            "lambda": lambda_ref,
            "eigenvalue_error": 0.0,
            "residual_L2_mean": 0.0,
        }
    )
    metrics = pd.DataFrame(rows)
    metrics.to_csv(OUT / "ansatz_metrics.csv", index=False)

    parameter_rows = []
    for i, (a, lam, exp_fit, residual_fit, coeffs) in enumerate(
        zip(A, ref_lambdas, exp_fits, residual_exp_fits, four_coeffs), start=1
    ):
        # Convert mean-orthonormal g_n into ordinary coefficients c_n in
        # u=c0+c1*cos(x)+..., already normalized to mean square one.
        c = coeffs.copy()
        c[1:] *= np.sqrt(2.0)
        parameter_rows.append(
            {
                "i": i,
                "a_i": a,
                "lambda_i": lam,
                "q_i=2a_i": 2.0 * a,
                "exp_b_i": exp_fit[0],
                "residual_fit_b_i": residual_fit[0],
                "fourier_c0": c[0],
                "fourier_c1": c[1],
                "fourier_c2": c[2],
                "fourier_c3": c[3],
            }
        )
    params = pd.DataFrame(parameter_rows)
    params.to_csv(OUT / "fitted_parameters.csv", index=False)

    # Convergence of the separable Rayleigh-Ritz eigenvalue and full residual.
    convergence_rows = []
    for nmax in range(1, 11):
        pairs = []
        for a in A:
            mu_i, g = ground_coefficients(a, nmax)
            _, residual_i = rayleigh_and_residual(a, g)
            pairs.append((mu_i, residual_i))
        mu_n, residual_n = product_metrics(pairs)
        convergence_rows.append(
            {
                "max_harmonic": nmax,
                "lambda": mu_n,
                "abs_eigenvalue_error": abs(mu_n - lambda_ref),
                "residual_L2_mean": residual_n,
            }
        )
    convergence = pd.DataFrame(convergence_rows)
    convergence.to_csv(OUT / "fourier_convergence.csv", index=False)

    fig, axes = plt.subplots(1, 2, figsize=(10.5, 4.2))
    axes[0].semilogy(
        convergence["max_harmonic"],
        np.maximum(convergence["abs_eigenvalue_error"], 1e-18),
        "o-",
        label=r"$|\lambda_N-\lambda|$",
    )
    axes[0].semilogy(
        convergence["max_harmonic"],
        np.maximum(convergence["residual_L2_mean"], 1e-18),
        "s-",
        label=r"$\|(H-\lambda_N)\psi_N\|_{\rm mean}$",
    )
    axes[0].set(xlabel="largest retained harmonic N", ylabel="error", title="Fourier convergence")
    axes[0].grid(True, which="both", alpha=0.3)
    axes[0].legend()

    x = np.linspace(0.0, 2.0 * np.pi, 600)
    for i, (a, (_, g)) in enumerate(zip(A, refs), start=1):
        basis = np.vstack([np.ones_like(x)] + [np.sqrt(2.0) * np.cos(n * x) for n in range(1, len(g))])
        axes[1].plot(x, g @ basis, label=rf"$i={i},\ a_i={a:.4f}$")
    axes[1].set(xlabel=r"$x_i$", ylabel=r"$u_i(x_i)$", title="Normalized exact 1D factors")
    axes[1].grid(True, alpha=0.3)
    axes[1].legend(fontsize=8)
    fig.suptitle(r"Final ansatz: $\psi(\mathbf{x})=\prod_i u_i(x_i)$, $u_i\propto \mathrm{ce}_0(x_i/2,2a_i)$")
    fig.tight_layout()
    fig.savefig(OUT / "diagnostics.png", dpi=180)
    plt.close(fig)

    # Reproducibility checks: normalized factors, ground-state positivity, and values.
    for _, g in refs:
        if abs(np.dot(g, g) - 1.0) > 1e-13:
            raise AssertionError("normalization failure")
        if g @ np.array([1.0] + [np.sqrt(2.0) * (-1.0) ** n for n in range(1, len(g))]) <= 0.0:
            raise AssertionError("unexpected ground-state sign")

    print(metrics.to_string(index=False, float_format=lambda value: f"{value:.15g}"))
    print("\nParameters and compact Fourier coefficients:")
    print(params.to_string(index=False, float_format=lambda value: f"{value:.15g}"))
    print(f"\nReference lambda = {lambda_ref:.17g}")
    print(f"Maximum scipy Mathieu cross-check difference = {crosscheck_error:.3e}")


if __name__ == "__main__":
    main()
