"""Iteration 2: higher-order perturbative Fourier ansatz."""

import csv
import json

import matplotlib.pyplot as plt
import numpy as np

from spectral_model import candidate_metrics, from_conventional, ground_state

AMPLITUDES = np.array(
    [
        0.162944737278636,
        0.181158387415124,
        0.025397363258701,
        0.182675171227804,
        0.126471849245082,
    ]
)


def perturbative_factor(a: float) -> np.ndarray:
    """Cosine coefficients through total order five in the recurrence."""
    c1 = -a + 7.0 * a**3 / 16.0 - 29.0 * a**5 / 72.0
    c2 = a**2 / 8.0 - 5.0 * a**4 / 72.0
    c3 = -a**3 / 144.0 + 13.0 * a**5 / 3072.0
    c4 = a**4 / 4608.0
    c5 = -a**5 / 230400.0
    return from_conventional([1.0, c1, c2, c3, c4, c5])


def perturbative_eigenvalue(a: float) -> float:
    """Mathieu characteristic value through order a^6."""
    return -a**2 / 2.0 + 7.0 * a**4 / 32.0 - 29.0 * a**6 / 144.0


def main() -> None:
    factors = [perturbative_factor(float(a)) for a in AMPLITUDES]
    candidate_lambda = float(sum(perturbative_eigenvalue(a) for a in AMPLITUDES))
    metrics = candidate_metrics(AMPLITUDES, factors, candidate_lambda)
    with open("iteration2_metrics.json", "w", encoding="utf-8") as handle:
        json.dump(metrics, handle, indent=2)

    sweep = np.linspace(0.0, 0.2, 101)
    rows = []
    for a in sweep:
        exact, _ = ground_state(float(a), 48)
        quadratic = -a**2 / 2.0
        sixth_order = perturbative_eigenvalue(float(a))
        rows.append((a, exact, abs(quadratic - exact), abs(sixth_order - exact)))
    with open("iteration2_eigenvalue_sweep.csv", "w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle)
        writer.writerow(["a", "reference", "quadratic_abs_error", "sixth_order_abs_error"])
        writer.writerows(rows)

    rows_array = np.asarray(rows)
    fig, ax = plt.subplots(figsize=(7.2, 4.4))
    ax.semilogy(rows_array[1:, 0], rows_array[1:, 2], label=r"$-a^2/2$")
    ax.semilogy(rows_array[1:, 0], rows_array[1:, 3], label="sixth-order series")
    ax.set_xlabel(r"amplitude $a$")
    ax.set_ylabel("absolute 1D eigenvalue error")
    ax.set_title("Perturbative eigenvalue robustness on the relevant amplitude range")
    ax.grid(alpha=0.25)
    ax.legend()
    fig.tight_layout()
    fig.savefig("iteration2_eigenvalue_error.png", dpi=180)
    plt.close(fig)


if __name__ == "__main__":
    main()
