"""Iteration 1: evaluate the tempting drift-free radial harmonic ansatz."""

from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
A = 0.25
R = 1.0
D = 6
T = 2.0


def q_harmonic(r: np.ndarray) -> np.ndarray:
    """Radial harmonic interpolation for d=6 with q(A)=1 and q(R)=0."""
    return (r ** (2 - D) - R ** (2 - D)) / (A ** (2 - D) - R ** (2 - D))


def pde_residual(r: np.ndarray) -> np.ndarray:
    """Evaluate T Laplacian(q) - grad(V).grad(q), with V=10 r^2."""
    denominator = A ** (2 - D) - R ** (2 - D)
    q_prime = (2 - D) * r ** (1 - D) / denominator
    q_second = (2 - D) * (1 - D) * r ** (-D) / denominator
    laplacian = q_second + (D - 1) * q_prime / r
    return T * laplacian - 20.0 * r * q_prime


def main() -> None:
    r = np.linspace(A, R, 1001)
    q = q_harmonic(r)
    residual = pde_residual(r)
    table = pd.DataFrame({"r": r, "q_harmonic": q, "pde_residual": residual})
    table.to_csv(HERE / "iteration1_diagnostics.csv", index=False)

    fig, axes = plt.subplots(1, 2, figsize=(10, 4))
    axes[0].plot(r, q)
    axes[0].set(xlabel="r", ylabel="q", title="Iteration 1: harmonic guess")
    axes[0].grid(alpha=0.25)
    axes[1].plot(r, residual, color="tab:red")
    axes[1].axhline(0.0, color="black", linewidth=0.8)
    axes[1].set(xlabel="r", ylabel="Lq", title="PDE residual")
    axes[1].grid(alpha=0.25)
    fig.tight_layout()
    fig.savefig(HERE / "iteration1_harmonic_diagnostic.png", dpi=180)
    plt.close(fig)

    summary = (
        "Iteration 1: drift-free harmonic ansatz\n"
        f"q(A)={q[0]:.17g}\n"
        f"q(R)={q[-1]:.17g}\n"
        f"q range=[{q.min():.17g}, {q.max():.17g}]\n"
        f"max |Lq|={np.max(np.abs(residual)):.17g}\n"
        "Conclusion: boundary values and range pass, but the drift term makes the "
        "PDE residual large.\n"
    )
    (HERE / "iteration1_summary.txt").write_text(summary, encoding="utf-8")
    print(summary, end="")


if __name__ == "__main__":
    main()
