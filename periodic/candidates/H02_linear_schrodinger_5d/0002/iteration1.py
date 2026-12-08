"""Iteration 1: leading weak-potential perturbation ansatz."""

import json

import matplotlib.pyplot as plt
import numpy as np

from spectral_model import (
    candidate_metrics,
    evaluate_factor,
    from_conventional,
    ground_state,
)

AMPLITUDES = np.array(
    [0.162944737278636, 0.181158387415124, 0.025397363258701,
     0.182675171227804, 0.126471849245082]
)


def main() -> None:
    factors = [from_conventional([1.0, -a]) for a in AMPLITUDES]
    candidate_lambda = float(-0.5 * np.sum(AMPLITUDES**2))
    metrics = candidate_metrics(AMPLITUDES, factors, candidate_lambda)
    with open("iteration1_metrics.json", "w", encoding="utf-8") as handle:
        json.dump(metrics, handle, indent=2)

    x = np.linspace(0.0, 2.0 * np.pi, 600)
    index = int(np.argmax(AMPLITUDES))
    _, reference = ground_state(float(AMPLITUDES[index]), 48)
    approximation = evaluate_factor(factors[index], x)
    truth = evaluate_factor(reference, x)
    fig, axes = plt.subplots(2, 1, figsize=(7.2, 6.0), sharex=True)
    axes[0].plot(x, truth, label="Fourier reference")
    axes[0].plot(x, approximation, "--", label=r"$N(1-a\cos x)$")
    axes[0].set_ylabel(r"$\phi_a(x)$")
    axes[0].legend()
    axes[1].plot(x, approximation - truth)
    axes[1].axhline(0.0, color="black", linewidth=0.7)
    axes[1].set_xlabel(r"$x$")
    axes[1].set_ylabel("error")
    fig.suptitle(f"Iteration 1, worst amplitude a={AMPLITUDES[index]:.9f}")
    fig.tight_layout()
    fig.savefig("iteration1_factor_error.png", dpi=180)
    plt.close(fig)


if __name__ == "__main__":
    main()
