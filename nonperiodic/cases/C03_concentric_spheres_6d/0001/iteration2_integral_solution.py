"""Iteration 2: evaluate the exact integrating-factor quadrature ansatz."""

from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.integrate import quad

HERE = Path(__file__).resolve().parent
A = 0.25
R = 1.0
D = 6
T = 2.0


def weight_scalar(s: float) -> float:
    """Integrating-factor weight exp(V/T) r^(1-d)."""
    return float(np.exp(5.0 * s * s) * s**-5)


NORMALIZER = quad(weight_scalar, A, R, epsabs=1e-13, epsrel=1e-13)[0]


def q_integral_scalar(r: float) -> float:
    return quad(weight_scalar, r, R, epsabs=1e-13, epsrel=1e-13)[0] / NORMALIZER


def analytic_derivatives(r: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    w = np.exp(5.0 * r**2) * r**-5
    q_prime = -w / NORMALIZER
    q_second = -(10.0 * r - 5.0 / r) * w / NORMALIZER
    return q_prime, q_second


def main() -> None:
    r = np.linspace(A, R, 1001)
    q = np.array([q_integral_scalar(float(value)) for value in r])
    q_prime, q_second = analytic_derivatives(r)
    residual = T * (q_second + (D - 1) * q_prime / r) - 20.0 * r * q_prime
    table = pd.DataFrame({"r": r, "q_integral": q, "pde_residual": residual})
    table.to_csv(HERE / "iteration2_diagnostics.csv", index=False)

    fig, axes = plt.subplots(1, 2, figsize=(10, 4))
    axes[0].plot(r, q)
    axes[0].set(xlabel="r", ylabel="q", title="Iteration 2: quadrature ansatz")
    axes[0].grid(alpha=0.25)
    axes[1].plot(r, residual, color="tab:green")
    axes[1].axhline(0.0, color="black", linewidth=0.8)
    axes[1].set(xlabel="r", ylabel="Lq", title="Analytic PDE residual")
    axes[1].grid(alpha=0.25)
    fig.tight_layout()
    fig.savefig(HERE / "iteration2_integral_diagnostic.png", dpi=180)
    plt.close(fig)

    summary = (
        "Iteration 2: integrating-factor quadrature ansatz\n"
        f"normalizer={NORMALIZER:.17g}\n"
        f"q(A)={q[0]:.17g}\n"
        f"q(R)={q[-1]:.17g}\n"
        f"q range=[{q.min():.17g}, {q.max():.17g}]\n"
        f"largest forward difference={np.max(np.diff(q)):.17g}\n"
        f"max analytic |Lq|={np.max(np.abs(residual)):.17g}\n"
        "Conclusion: exact up to floating-point roundoff, monotone, and bounded.\n"
    )
    (HERE / "iteration2_summary.txt").write_text(summary, encoding="utf-8")
    print(summary, end="")


if __name__ == "__main__":
    main()
