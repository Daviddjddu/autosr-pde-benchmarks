"""Iteration 3: global-scale and Monte Carlo checks of the exact jump balance."""

from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

OUT = Path(__file__).resolve().parent
SEED = 20261018
D = 100
LAMBDA = 0.3
THETA = 0.3
M = 1.0
S = 0.01
EXACT_E_Z2 = M**2 + S**2
F = THETA**2 + LAMBDA * EXACT_E_Z2


def mc_jump_convergence(rng: np.random.Generator) -> pd.DataFrame:
    checkpoints = np.array([100, 300, 1_000, 3_000, 10_000, 30_000, 100_000])
    sums = 0.0
    sums_sq = 0.0
    done = 0
    rows = []
    for target in checkpoints:
        count = int(target - done)
        z = rng.normal(M, S, size=(count, D))
        values = np.mean(z * z, axis=1)
        sums += float(np.sum(values))
        sums_sq += float(np.sum(values * values))
        done = int(target)
        mean = sums / done
        variance = max((sums_sq - done * mean * mean) / (done - 1), 0.0)
        se = np.sqrt(variance / done)
        rows.append(
            {
                "samples": done,
                "mc_E_mean_Z2": mean,
                "exact_E_mean_Z2": EXACT_E_Z2,
                "abs_error": abs(mean - EXACT_E_Z2),
                "standard_error": se,
                "jump_term_error": LAMBDA * (mean - EXACT_E_Z2),
            }
        )
    return pd.DataFrame(rows)


def cancellation_diagnostic(rng: np.random.Generator) -> pd.DataFrame:
    rows = []
    z = rng.normal(M, S, size=D)
    stable = np.mean(z * z)
    direction = rng.normal(size=D)
    direction /= np.linalg.norm(direction)
    for scale in np.logspace(-6, 10, 17):
        x = scale * direction
        qx = np.mean(x * x)
        qxz = np.mean((x + z) ** 2)
        grad_dot_z = np.dot(2.0 * x / D, z)
        naive = qxz - qx - grad_dot_z
        rows.append(
            {
                "x_norm": np.linalg.norm(x),
                "naive_compensated_increment": naive,
                "stable_compensated_increment": stable,
                "absolute_difference": abs(naive - stable),
            }
        )
    return pd.DataFrame(rows)


def main() -> None:
    rng = np.random.default_rng(SEED)
    mc = mc_jump_convergence(rng)
    mc.to_csv(OUT / "iteration3_mc_jump.csv", index=False)
    cancellation = cancellation_diagnostic(rng)
    cancellation.to_csv(OUT / "iteration3_cancellation.csv", index=False)

    fig, axes = plt.subplots(1, 2, figsize=(10.5, 4.2))
    axes[0].loglog(mc["samples"], mc["abs_error"], marker="o", label="MC error")
    axes[0].loglog(mc["samples"], mc["standard_error"], marker="s", label="estimated SE")
    axes[0].set_xlabel("jump samples")
    axes[0].set_ylabel("absolute error in E[||Z||²/d]")
    axes[0].set_title("Monte Carlo convergence")
    axes[0].legend()

    axes[1].loglog(
        cancellation["x_norm"],
        np.maximum(cancellation["absolute_difference"], np.finfo(float).tiny),
        marker="o",
    )
    axes[1].set_xlabel("||x||")
    axes[1].set_ylabel("naive vs stable increment error")
    axes[1].set_title("Floating-point cancellation only")
    fig.suptitle("u(t,x)=||x||²/100, F=0.39003")
    fig.tight_layout()
    fig.savefig(OUT / "iteration3_diagnostics.png", dpi=180)
    plt.close(fig)

    final = mc.iloc[-1]
    print(mc.to_string(index=False))
    print(f"F = {F:.12g}")
    print(f"final MC jump residual error = {LAMBDA * final['abs_error']:.6g}")
    print(f"analytic PDE residual = {THETA**2 + LAMBDA * EXACT_E_Z2 - F:.17g}")


if __name__ == "__main__":
    main()
