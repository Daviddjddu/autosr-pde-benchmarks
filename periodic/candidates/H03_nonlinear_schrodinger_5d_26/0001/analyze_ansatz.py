"""Reproducible discovery and verification for the 5-D nonlinear eigenproblem.

The three labelled iterations are deliberately kept in one script so that the
candidate-selection path, as well as the final exact residual check, is
reproducible.  Run with:
    timeout 600 /autosr/.venv/bin/python analyze_ansatz.py
"""

from __future__ import annotations

import json
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from scipy.optimize import least_squares
from scipy.special import i0

OUT = Path(__file__).resolve().parent
SEED = 1741
D = 5
C = 1.104085531496
LAMBDA_EXACT = -3.0


def potential(s: np.ndarray, t: np.ndarray) -> np.ndarray:
    """V represented through S=sum cos(x_i), T=sum sin(x_i)^2."""
    return -(np.exp(2.0 * s / D) / C**2) + t / D**2 - s / D - 3.0


def relative_residual(theta: np.ndarray, s: np.ndarray, t: np.ndarray) -> np.ndarray:
    """(-Delta psi+psi^3+V psi-lambda psi)/psi for psi=A exp(beta*S)."""
    log_a, beta, lam = theta
    a2 = np.exp(2.0 * log_a)
    return beta * s - beta**2 * t + a2 * np.exp(2.0 * beta * s) + potential(s, t) - lam


def field_residual(theta: np.ndarray, s: np.ndarray, t: np.ndarray) -> np.ndarray:
    """Unscaled PDE residual; used to test an alternative fitting objective."""
    log_a, beta, _ = theta
    return np.exp(log_a + beta * s) * relative_residual(theta, s, t)


def fit(objective, x0: np.ndarray, s: np.ndarray, t: np.ndarray):
    result = least_squares(
        objective, x0=x0, args=(s, t), max_nfev=5000, xtol=1e-14, ftol=1e-14, gtol=1e-14
    )
    rms = float(np.sqrt(np.mean(objective(result.x, s, t) ** 2)))
    return result, rms


def energy_density(psi: np.ndarray, grad_sq: np.ndarray, v: np.ndarray) -> np.ndarray:
    """Energy whose norm-constrained Euler equation is the supplied PDE."""
    return 0.5 * grad_sq + 0.25 * psi**4 + 0.5 * v * psi**2


def main() -> None:
    rng = np.random.default_rng(SEED)
    # Sobol-like uniform sampling is unnecessary here: a fixed iid test set
    # deliberately makes the fitted-candidate exercise independent of the
    # symbolic derivation below.
    x_fit = rng.uniform(0.0, 2.0 * np.pi, size=(40000, D))
    s_fit = np.cos(x_fit).sum(axis=1)
    t_fit = (np.sin(x_fit) ** 2).sum(axis=1)

    # Iteration 1: constant state.  Its best lambda is the mean of 1+V.
    r_const_without_lambda = 1.0 + potential(s_fit, t_fit)
    lambda_const = float(np.mean(r_const_without_lambda))
    rms_const = float(np.sqrt(np.mean((r_const_without_lambda - lambda_const) ** 2)))

    # Iteration 2: a generic separable exponential, fitted in two valid forms.
    x0 = np.array([np.log(0.9), 0.15, -2.8])
    rel_fit, rms_relative = fit(relative_residual, x0, s_fit, t_fit)
    field_fit, rms_field = fit(field_residual, x0, s_fit, t_fit)

    # Iteration 3: coefficients inferred by cancellation and verified on a
    # disjoint sample.  A=1/c and beta=1/d make every variable term cancel.
    exact = np.array([-np.log(C), 1.0 / D, LAMBDA_EXACT])
    x_test = rng.uniform(0.0, 2.0 * np.pi, size=(100000, D))
    s_test = np.cos(x_test).sum(axis=1)
    t_test = (np.sin(x_test) ** 2).sum(axis=1)
    r_exact = relative_residual(exact, s_test, t_test)
    f_exact = field_residual(exact, s_test, t_test)

    # Normalization factors exactly, because the integrand factorizes.
    c_from_integral = i0(2.0 / D) ** (D / 2.0)
    norm_ratio = i0(2.0 / D) ** D / C**2  # integral psi^2/(2*pi)^d

    # Sensitivity / local identifiability for the preferred relative residual
    # formulation.  (It is well conditioned because psi is strictly positive.)
    jac = rel_fit.jac
    singular_values = np.linalg.svd(jac, compute_uv=False)
    sigma2 = np.sum(relative_residual(rel_fit.x, s_fit, t_fit) ** 2) / (len(s_fit) - 3)
    covariance = sigma2 * np.linalg.inv(jac.T @ jac)
    stderr = np.sqrt(np.diag(covariance))

    # Energy check against smooth, mean-zero perturbations normalized back to
    # the prescribed L2 norm.  This is supporting evidence for ground-state
    # selection, not a substitute for the exact positive solution argument.
    # Pair every point with the coordinate-1/coordinate-2 swap.  This makes
    # the chosen h=cos(x1)-cos(x2) exactly tangent to the norm constraint in
    # the finite-sample diagnostic, rather than only tangent in expectation.
    x_energy_base = rng.uniform(0.0, 2.0 * np.pi, size=(125000, D))
    x_energy = np.concatenate(
        (x_energy_base, x_energy_base[:, [1, 0, 2, 3, 4]]), axis=0
    )
    s_energy = np.cos(x_energy).sum(axis=1)
    t_energy = (np.sin(x_energy) ** 2).sum(axis=1)
    phi = np.exp(s_energy / D) / C
    grad_phi = phi[:, None] * (-np.sin(x_energy) / D)
    v_energy = potential(s_energy, t_energy)
    # Normalize the reference with the identical quadrature rule; otherwise a
    # small Monte-Carlo norm error produces a spurious first-order comparison.
    base_scale = 1.0 / np.sqrt(np.mean(phi**2))
    base_energy = float(
        np.mean(
            energy_density(
                base_scale * phi, ((base_scale * grad_phi) ** 2).sum(axis=1), v_energy
            )
        )
    )
    perturb_energy = []
    for epsilon in (0.03, 0.08, 0.15):
        h = np.cos(x_energy[:, 0]) - np.cos(x_energy[:, 1])
        grad_h = np.zeros_like(x_energy)
        grad_h[:, 0] = -np.sin(x_energy[:, 0])
        grad_h[:, 1] = np.sin(x_energy[:, 1])
        raw = phi * (1.0 + epsilon * h)
        grad_raw = (
            grad_phi * (1.0 + epsilon * h[:, None]) + phi[:, None] * epsilon * grad_h
        )
        scale = 1.0 / np.sqrt(np.mean(raw**2))
        e = float(
            np.mean(
                energy_density(
                    scale * raw, ((scale * grad_raw) ** 2).sum(axis=1), v_energy
                )
            )
        )
        perturb_energy.append([epsilon, e, e - base_energy])

    rows = [
        ["iteration 1: constant psi=1", lambda_const, np.nan, np.nan, rms_const],
        [
            "iteration 2a: exp; relative residual fit",
            rel_fit.x[2],
            np.exp(rel_fit.x[0]),
            rel_fit.x[1],
            rms_relative,
        ],
        [
            "iteration 2b: exp; direct field-residual fit",
            field_fit.x[2],
            np.exp(field_fit.x[0]),
            field_fit.x[1],
            rms_field,
        ],
        [
            "iteration 3: cancellation coefficients",
            exact[2],
            np.exp(exact[0]),
            exact[1],
            float(np.sqrt(np.mean(r_exact**2))),
        ],
    ]
    np.savetxt(
        OUT / "candidate_comparison.csv",
        np.asarray(rows, dtype=object),
        delimiter=",",
        fmt="%s",
        header="candidate,lambda,A,beta,objective_RMS",
        comments="",
    )
    np.savetxt(
        OUT / "perturbation_energy.csv",
        np.asarray(perturb_energy),
        delimiter=",",
        fmt="%.12g",
        header="epsilon,mean_energy,energy_minus_base",
        comments="",
    )

    metrics = {
        "seed": SEED,
        "d": D,
        "provided_c": C,
        "c_from_factorized_normalization": float(c_from_integral),
        "normalization_ratio": float(norm_ratio),
        "constant_rms_relative_residual": rms_const,
        "relative_fit": {
            "A": float(np.exp(rel_fit.x[0])),
            "beta": float(rel_fit.x[1]),
            "lambda": float(rel_fit.x[2]),
            "rms": rms_relative,
            "stderr_logA_beta_lambda": stderr.tolist(),
        },
        "field_fit": {
            "A": float(np.exp(field_fit.x[0])),
            "beta": float(field_fit.x[1]),
            "lambda": float(field_fit.x[2]),
            "rms": rms_field,
        },
        "exact_test_relative_rms": float(np.sqrt(np.mean(r_exact**2))),
        "exact_test_relative_max_abs": float(np.max(np.abs(r_exact))),
        "exact_test_field_max_abs": float(np.max(np.abs(f_exact))),
        "relative_fit_jacobian_singular_values": singular_values.tolist(),
        "base_energy_per_volume": base_energy,
        "perturbation_energy": perturb_energy,
    }
    (OUT / "metrics.json").write_text(json.dumps(metrics, indent=2) + "\n")

    # Residual distribution on the independent 100,000-point sample.
    plt.figure(figsize=(7.2, 4.5))
    plt.hist(r_exact, bins=100, color="#376795")
    plt.xlabel("relative PDE residual")
    plt.ylabel("count")
    plt.title(r"Exact $\psi=c^{-1}\exp(\sum_i\cos x_i/5)$; $\lambda=-3$")
    plt.ticklabel_format(axis="x", style="sci", scilimits=(0, 0))
    plt.tight_layout()
    plt.savefig(OUT / "exact_residual_histogram.png", dpi=180)
    plt.close()

    names = [r[0].replace("iteration ", "it. ") for r in rows]
    values = [max(float(r[-1]), 1e-17) for r in rows]
    plt.figure(figsize=(9.0, 4.8))
    plt.bar(
        range(len(names)), values, color=["#b34d4d", "#d79242", "#d79242", "#357a38"]
    )
    plt.yscale("log")
    plt.xticks(range(len(names)), names, rotation=13, ha="right")
    plt.ylabel("RMS residual (the objective used)")
    plt.title("Three ansatz iterations: residual reduction")
    plt.tight_layout()
    plt.savefig(OUT / "candidate_residuals.png", dpi=180)
    plt.close()

    plt.figure(figsize=(6.6, 4.4))
    p = np.asarray(perturb_energy)
    plt.plot(p[:, 0], p[:, 2], "o-", color="#53377a")
    plt.axhline(0.0, color="black", linewidth=0.8)
    plt.xlabel(r"perturbation amplitude $\epsilon$")
    plt.ylabel("energy change per volume")
    plt.title("Normalized smooth perturbations of the positive solution")
    plt.tight_layout()
    plt.savefig(OUT / "perturbation_energy.png", dpi=180)
    plt.close()


if __name__ == "__main__":
    main()
