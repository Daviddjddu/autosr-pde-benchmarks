"""Three-stage reproducible analysis of the 24D NLS ansatz.

The stages are deliberately explicit:
1. infer the two parameters in u=A exp(b sum cos(x_i)) numerically;
2. verify the simplified residual and quantify parameter sensitivity;
3. evaluate the separable 24D integral at high precision.
"""

from __future__ import annotations

import argparse
import csv
from pathlib import Path

import matplotlib.pyplot as plt
import mpmath as mp
import numpy as np
from scipy.optimize import least_squares

D = 24
TARGET_TEXT = "12978330.4885762528832036652802874678041945172225455022002258"
SEED = 240318


def sample_cube(n: int, seed: int = SEED) -> np.ndarray:
    """Uniform deterministic sample from [-1,1]^24."""
    return np.random.default_rng(seed).uniform(-1.0, 1.0, size=(n, D))


def normalized_residual(x: np.ndarray, amplitude: float, exponent: float) -> np.ndarray:
    """Return PDE residual divided by u for u=A exp(b sum cos x_i)."""
    cosine_sum = np.cos(x).sum(axis=1)
    sine_square_sum = np.sin(x) ** 2
    sine_square_sum = sine_square_sum.sum(axis=1)
    return (
        (D**-2 - exponent**2) * sine_square_sum
        + (exponent - D**-1) * cosine_sum
        + amplitude**2 * np.exp(2.0 * exponent * cosine_sum)
        - (1.0 / 9.0) * np.exp(2.0 * cosine_sum / D)
    )


def stage1(workdir: Path) -> tuple[float, float]:
    """Fit A,b from collocation residuals using several fitting formulations."""
    train = sample_cube(2048)
    starts = [(0.2, 0.02), (0.6, 0.07), (1.0, -0.03), (-0.4, 0.05)]
    rows: list[dict[str, float | str | int]] = []
    for objective in ("absolute", "relative_scaled", "robust"):
        for start_id, start in enumerate(starts):

            def residual(
                parameters: np.ndarray, formulation: str = objective
            ) -> np.ndarray:
                raw = normalized_residual(train, parameters[0], parameters[1])
                if formulation == "relative_scaled":
                    scale = 1.0 + np.abs(
                        (1.0 / 9.0) * np.exp(2.0 * np.cos(train).sum(axis=1) / D)
                    )
                    return raw / scale
                return raw

            loss = "soft_l1" if objective == "robust" else "linear"
            result = least_squares(
                residual,
                x0=np.asarray(start),
                bounds=([-2.0, -0.25], [2.0, 0.25]),
                loss=loss,
                xtol=1e-14,
                ftol=1e-14,
                gtol=1e-14,
                max_nfev=5000,
            )
            rows.append(
                {
                    "objective": objective,
                    "start_id": start_id,
                    "start_A": start[0],
                    "start_b": start[1],
                    "fit_A": result.x[0],
                    "fit_b": result.x[1],
                    "rms_R_over_u": float(np.sqrt(np.mean(residual(result.x) ** 2))),
                    "success": int(result.success),
                }
            )

    with (workdir / "iteration1_fits.csv").open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)

    positive = [row for row in rows if float(row["fit_A"]) > 0]
    best = min(positive, key=lambda row: float(row["rms_R_over_u"]))
    return float(best["fit_A"]), float(best["fit_b"])


def stage2(workdir: Path, fitted_a: float, fitted_b: float) -> None:
    """Verify exact coefficients on fresh points and map local sensitivity."""
    validation = sample_cube(100_000, seed=SEED + 1)
    exact_a, exact_b = 1.0 / 3.0, 1.0 / D
    candidates = [
        ("stage1_fit", fitted_a, fitted_b),
        ("exact_positive", exact_a, exact_b),
        ("exact_negative", -exact_a, exact_b),
        ("rounded_4dp", round(exact_a, 4), round(exact_b, 4)),
        ("A_plus_1pct", exact_a * 1.01, exact_b),
        ("b_plus_1pct", exact_a, exact_b * 1.01),
    ]
    rows = []
    for name, amplitude, exponent in candidates:
        residual = normalized_residual(validation, amplitude, exponent)
        rows.append(
            {
                "candidate": name,
                "A": amplitude,
                "b": exponent,
                "rms_R_over_u": float(np.sqrt(np.mean(residual**2))),
                "max_abs_R_over_u": float(np.max(np.abs(residual))),
            }
        )
    with (workdir / "iteration2_residuals.csv").open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)

    perturbations = np.linspace(-0.03, 0.03, 121)
    a_rms, b_rms = [], []
    plot_sample = validation[:10_000]
    for delta in perturbations:
        ra = normalized_residual(plot_sample, exact_a * (1 + delta), exact_b)
        rb = normalized_residual(plot_sample, exact_a, exact_b * (1 + delta))
        a_rms.append(np.sqrt(np.mean(ra**2)))
        b_rms.append(np.sqrt(np.mean(rb**2)))
    fig, ax = plt.subplots(figsize=(7.0, 4.5))
    ax.semilogy(100 * perturbations, np.maximum(a_rms, 1e-18), label="perturb A")
    ax.semilogy(100 * perturbations, np.maximum(b_rms, 1e-18), label="perturb b")
    ax.set_xlabel("relative coefficient perturbation (%)")
    ax.set_ylabel(r"sample RMS of $R/u$")
    ax.set_title(r"$u=A\exp(b\sum_i\cos x_i)$; exact $A=1/3$, $b=1/24$")
    ax.grid(alpha=0.25)
    ax.legend()
    fig.tight_layout()
    fig.savefig(workdir / "iteration2_sensitivity.png", dpi=180)
    plt.close(fig)


def stage3(workdir: Path) -> tuple[mp.mpf, mp.mpf]:
    """Compute the 24D integral by separability with guard digits."""
    mp.mp.dps = 110
    one_dimensional = mp.quad(lambda t: mp.exp(mp.cos(t) / D), [-1, 1])
    mass = one_dimensional**D / 3
    target = mp.mpf(TARGET_TEXT)
    rounded_tolerance = mp.mpf("1e-52")
    discrepancy = abs(mass - target)
    lines = [
        "iteration=3",
        f"mpmath_dps={mp.mp.dps}",
        f"one_dimensional_factor={mp.nstr(one_dimensional, 105)}",
        f"computed_mass={mp.nstr(mass, 105)}",
        f"stated_decimal={TARGET_TEXT}",
        f"absolute_discrepancy={mp.nstr(discrepancy, 20)}",
        f"allowed_rounding_error={mp.nstr(rounded_tolerance, 5)}",
        f"within_rounding_error={discrepancy < rounded_tolerance}",
    ]
    (workdir / "iteration3_mass.txt").write_text("\n".join(lines) + "\n")
    return mass, discrepancy


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--workdir", type=Path, default=Path(__file__).resolve().parent)
    args = parser.parse_args()
    args.workdir.mkdir(parents=True, exist_ok=True)

    fitted_a, fitted_b = stage1(args.workdir)
    stage2(args.workdir, fitted_a, fitted_b)
    mass, discrepancy = stage3(args.workdir)
    print(f"stage1 best positive fit: A={fitted_a:.17g}, b={fitted_b:.17g}")
    print(f"stage3 mass: {mp.nstr(mass, 75)}")
    print(f"absolute discrepancy: {mp.nstr(discrepancy, 8)}")


if __name__ == "__main__":
    main()
