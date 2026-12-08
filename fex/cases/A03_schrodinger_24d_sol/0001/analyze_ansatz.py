"""Fit and diagnose exponential ansatzes for the 24D stationary PDE.

The script uses deterministic Sobol collocation points and exact factorization of
the mean integral into one-dimensional quadrature.  It compares raw PDE
residual and residual-divided-by-u objectives.
"""

from __future__ import annotations

import csv
from dataclasses import dataclass
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from scipy.integrate import quad
from scipy.optimize import least_squares
from scipy.stats import qmc

D = 24
SEED = 20261018
N_FIT = 4096
N_TEST = 16384
HERE = Path(__file__).resolve().parent


def features(x: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Return C, Q, and Delta Q for rows of x."""
    c = np.cos(x).sum(axis=1) / D
    q = np.square(np.sin(x)).sum(axis=1) / D**2
    delta_q = 2.0 * np.cos(2.0 * x).sum(axis=1) / D**2
    return c, q, delta_q


def mean_u(params: np.ndarray, enriched: bool) -> float:
    """Compute the cube-average of u using separability and 1D quadrature."""
    a, b = params[:2]
    qcoef = params[2] if enriched else 0.0

    def integrand(s: float) -> float:
        return np.exp(b * np.cos(s) / D + qcoef * np.sin(s) ** 2 / D**2)

    one_dimensional_mean = 0.5 * quad(integrand, -1.0, 1.0, epsabs=1e-13)[0]
    return float(np.exp(a) * one_dimensional_mean**D)


TARGET_MEAN = mean_u(np.array([np.log(1.0 / 3.0), 1.0]), enriched=False)


def residual(
    params: np.ndarray,
    x: np.ndarray,
    enriched: bool,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Return raw R, normalized R/u, and u for an exponential ansatz."""
    a, b = params[:2]
    qcoef = params[2] if enriched else 0.0
    c, q, delta_q = features(x)
    log_u = a + b * c + qcoef * q
    u = np.exp(log_u)

    grad_c = -np.sin(x) / D
    grad_q = np.sin(2.0 * x) / D**2
    grad_log_sq = np.square(b * grad_c + qcoef * grad_q).sum(axis=1)
    delta_log = -b * c + qcoef * delta_q
    potential = -(1.0 / 9.0) * np.exp(2.0 * c) + q - c
    normalized = -delta_log - grad_log_sq + u**2 + potential
    return u * normalized, normalized, u


def objective(
    free_params: np.ndarray,
    x: np.ndarray,
    enriched: bool,
    formulation: str,
    fixed_b: float | None = None,
) -> np.ndarray:
    params = np.array([free_params[0], fixed_b]) if fixed_b is not None else free_params
    raw, normalized, _ = residual(params, x, enriched)
    pde_part = raw if formulation == "raw" else normalized
    # Give one scalar integral constraint comparable total influence to the RMS
    # collocation residual, while retaining all pointwise PDE information.
    mean_part = np.sqrt(x.shape[0]) * (mean_u(params, enriched) / TARGET_MEAN - 1.0)
    return np.concatenate((pde_part, np.array([mean_part])))


@dataclass
class FitResult:
    iteration: str
    formulation: str
    params: np.ndarray
    train_rms: float
    test_rms: float
    test_max: float
    mean_relative_error: float
    jacobian_condition: float


def fit_model(
    iteration: str,
    initial: np.ndarray,
    x_fit: np.ndarray,
    x_test: np.ndarray,
    enriched: bool,
    formulation: str,
    fixed_b: float | None = None,
) -> FitResult:
    fit = least_squares(
        objective,
        initial,
        args=(x_fit, enriched, formulation, fixed_b),
        method="trf",
        xtol=1e-13,
        ftol=1e-13,
        gtol=1e-13,
        max_nfev=2000,
    )
    params = np.array([fit.x[0], fixed_b]) if fixed_b is not None else fit.x
    train_raw, _, _ = residual(params, x_fit, enriched)
    test_raw, _, _ = residual(params, x_test, enriched)
    singular_values = np.linalg.svd(fit.jac, compute_uv=False)
    condition = float(singular_values[0] / singular_values[-1])
    return FitResult(
        iteration=iteration,
        formulation=formulation,
        params=params,
        train_rms=float(np.sqrt(np.mean(train_raw**2))),
        test_rms=float(np.sqrt(np.mean(test_raw**2))),
        test_max=float(np.max(np.abs(test_raw))),
        mean_relative_error=float(mean_u(params, enriched) / TARGET_MEAN - 1.0),
        jacobian_condition=condition,
    )


def write_results(results: list[FitResult]) -> None:
    fieldnames = [
        "iteration",
        "formulation",
        "a_log_amplitude",
        "b_C",
        "c_Q",
        "amplitude",
        "train_raw_rms",
        "test_raw_rms",
        "test_raw_max_abs",
        "mean_relative_error",
        "jacobian_condition",
    ]
    with (HERE / "fit_results.csv").open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames)
        writer.writeheader()
        for result in results:
            qcoef = result.params[2] if result.params.size == 3 else 0.0
            writer.writerow(
                {
                    "iteration": result.iteration,
                    "formulation": result.formulation,
                    "a_log_amplitude": f"{result.params[0]:.17g}",
                    "b_C": f"{result.params[1]:.17g}",
                    "c_Q": f"{qcoef:.17g}",
                    "amplitude": f"{np.exp(result.params[0]):.17g}",
                    "train_raw_rms": f"{result.train_rms:.9e}",
                    "test_raw_rms": f"{result.test_rms:.9e}",
                    "test_raw_max_abs": f"{result.test_max:.9e}",
                    "mean_relative_error": f"{result.mean_relative_error:.9e}",
                    "jacobian_condition": f"{result.jacobian_condition:.9e}",
                }
            )


def write_robustness_results(x_fit: np.ndarray, x_test: np.ndarray) -> None:
    """Run deliberately dispersed starts to expose local-fit failures."""
    configurations = [
        (
            "general",
            False,
            [
                np.array([np.log(amplitude), b])
                for amplitude, b in (
                    (0.12, -0.5),
                    (0.2, 0.2),
                    (0.3, 0.8),
                    (0.5, 1.5),
                    (0.8, 2.5),
                )
            ],
        ),
        (
            "enriched",
            True,
            [
                np.array([np.log(amplitude), b, qcoef])
                for amplitude, b, qcoef in (
                    (0.12, -0.5, -1.0),
                    (0.2, 0.2, 0.5),
                    (0.3, 0.8, 0.15),
                    (0.5, 1.5, -0.5),
                    (0.8, 2.5, 1.0),
                )
            ],
        ),
    ]
    fieldnames = [
        "model",
        "formulation",
        "start_index",
        "a_log_amplitude",
        "b_C",
        "c_Q",
        "test_raw_rms",
        "test_raw_max_abs",
    ]
    with (HERE / "robustness_results.csv").open(
        "w", newline="", encoding="utf-8"
    ) as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames)
        writer.writeheader()
        for model, enriched, starts in configurations:
            for formulation in ("raw", "normalized"):
                for index, initial in enumerate(starts):
                    result = fit_model(
                        model,
                        initial,
                        x_fit,
                        x_test,
                        enriched,
                        formulation,
                    )
                    qcoef = result.params[2] if enriched else 0.0
                    writer.writerow(
                        {
                            "model": model,
                            "formulation": formulation,
                            "start_index": index,
                            "a_log_amplitude": f"{result.params[0]:.17g}",
                            "b_C": f"{result.params[1]:.17g}",
                            "c_Q": f"{qcoef:.17g}",
                            "test_raw_rms": f"{result.test_rms:.9e}",
                            "test_raw_max_abs": f"{result.test_max:.9e}",
                        }
                    )


def make_diagnostic_plot(results: list[FitResult], x_test: np.ndarray) -> None:
    selected = {
        (result.iteration, result.formulation): result
        for result in results
        if result.formulation == "normalized"
    }
    fig, axes = plt.subplots(1, 2, figsize=(11, 4.2))
    colors = ["#d95f02", "#1b9e77", "#7570b3"]
    for (label, result), color in zip(selected.items(), colors, strict=True):
        enriched = result.params.size == 3
        raw, _, _ = residual(result.params, x_test, enriched)
        ordered = np.sort(np.abs(raw))
        exceedance = 1.0 - (np.arange(ordered.size) + 0.5) / ordered.size
        axes[0].semilogy(
            ordered,
            np.maximum(exceedance, 0.5 / ordered.size),
            color=color,
            label=label[0],
        )

    c_test, _, _ = features(x_test)
    exact_params = np.array([np.log(1.0 / 3.0), 1.0])
    exact_raw, _, _ = residual(exact_params, x_test, enriched=False)
    axes[1].scatter(c_test, exact_raw, s=4, alpha=0.25, color="#1b9e77")
    axes[1].axhline(0.0, color="black", linewidth=0.8)
    axes[1].set_xlabel("C(x)")
    axes[1].set_ylabel("raw PDE residual R(x)")
    axes[1].set_title("Exact ansatz residual vs. C")
    axes[0].set_xlabel("sorted |R(x)|")
    axes[0].set_ylabel("exceedance fraction")
    axes[0].set_title("Held-out residual tails")
    axes[0].legend(fontsize=8)
    fig.suptitle(r"Candidate diagnostics; final $u(x)=\frac{1}{3}e^{C(x)}$")
    fig.tight_layout()
    fig.savefig(HERE / "residual_diagnostics.png", dpi=180)
    plt.close(fig)


def main() -> None:
    sampler_fit = qmc.Sobol(D, scramble=True, seed=SEED)
    sampler_test = qmc.Sobol(D, scramble=True, seed=SEED + 1)
    x_fit = 2.0 * sampler_fit.random_base2(int(np.log2(N_FIT))) - 1.0
    x_test = 2.0 * sampler_test.random_base2(int(np.log2(N_TEST))) - 1.0

    results: list[FitResult] = []
    # Iteration 1: flexible amplitude and exponent coefficient.
    for formulation in ("raw", "normalized"):
        results.append(
            fit_model(
                "1_general_exp_a_plus_bC",
                np.array([np.log(0.28), 0.75]),
                x_fit,
                x_test,
                enriched=False,
                formulation=formulation,
            )
        )

    # Iteration 2: theoretical differentiation fixes b=1, leaving only a.
    for formulation in ("raw", "normalized"):
        results.append(
            fit_model(
                "2_theory_reduced_exp",
                np.array([np.log(0.35)]),
                x_fit,
                x_test,
                enriched=False,
                formulation=formulation,
                fixed_b=1.0,
            )
        )

    # Iteration 3: permit a Q correction and test whether data demand it.
    for formulation in ("raw", "normalized"):
        results.append(
            fit_model(
                "3_enriched_exp_a_plus_bC_plus_cQ",
                np.array([np.log(0.30), 0.85, 0.15]),
                x_fit,
                x_test,
                enriched=True,
                formulation=formulation,
            )
        )

    write_results(results)
    write_robustness_results(x_fit, x_test)
    make_diagnostic_plot(results, x_test)

    exact = np.array([np.log(1.0 / 3.0), 1.0])
    exact_raw, exact_normalized, _ = residual(exact, x_test, enriched=False)
    print(f"target mean = {TARGET_MEAN:.17g}")
    print(f"exact test raw RMS = {np.sqrt(np.mean(exact_raw**2)):.9e}")
    print(f"exact test raw max = {np.max(np.abs(exact_raw)):.9e}")
    print(f"exact normalized max = {np.max(np.abs(exact_normalized)):.9e}")
    for result in results:
        print(
            result.iteration,
            result.formulation,
            "params=",
            np.array2string(result.params, precision=12),
            f"test_rms={result.test_rms:.3e}",
            f"cond={result.jacobian_condition:.3e}",
        )


if __name__ == "__main__":
    main()
