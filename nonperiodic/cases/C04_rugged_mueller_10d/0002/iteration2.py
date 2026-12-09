"""Iteration 2: compare polynomial corrections and fitting formulations."""

import csv
import json

import matplotlib.pyplot as plt
import numpy as np
from scipy.optimize import least_squares

from common import ansatz, design, geometric_factors, metrics


def initial_logodds(s: np.ndarray, t: np.ndarray, q: np.ndarray, degree: int) -> np.ndarray:
    pa, pb = geometric_factors(s, t)
    clipped = np.clip(q, 1e-5, 1.0 - 1e-5)
    target = np.log(clipped / (1.0 - clipped)) - np.log(pa / pb)
    # Downweight saturated regions where the reference logit is grid-sensitive.
    weight = np.sqrt(np.maximum(clipped * (1.0 - clipped), 0.01))
    matrix = design(s, t, degree)
    return np.linalg.lstsq(matrix * weight[:, None], target * weight, rcond=None)[0]


def fit_direct(
    s: np.ndarray,
    t: np.ndarray,
    q: np.ndarray,
    degree: int,
    initial: np.ndarray,
    loss: str,
) -> np.ndarray:
    result = least_squares(
        lambda c: ansatz(s, t, c, degree) - q,
        initial,
        loss=loss,
        f_scale=0.03,
        max_nfev=250,
        xtol=1e-12,
        ftol=1e-12,
        gtol=1e-12,
    )
    if not result.success:
        raise RuntimeError(result.message)
    return result.x


def main() -> None:
    data = np.load("reference.npz")
    active = data["active"]
    s, t, q = data["s"][active], data["t"][active], data["q"][active]
    ii, jj = np.nonzero(active)
    train = (ii + 2 * jj) % 4 != 0
    # Limit nonlinear work while retaining uniform coverage.
    fitpick = train & ((3 * ii + jj) % 3 == 0)
    rows = []
    saved = {}
    for degree in range(1, 5):
        init = initial_logodds(s[fitpick], t[fitpick], q[fitpick], degree)
        candidates = {
            "weighted_logodds": init,
            "direct_q": fit_direct(s[fitpick], t[fitpick], q[fitpick], degree, init, "linear"),
            "robust_q": fit_direct(s[fitpick], t[fitpick], q[fitpick], degree, init, "soft_l1"),
        }
        for objective, coeff in candidates.items():
            train_metrics = metrics(ansatz(s[train], t[train], coeff, degree), q[train])
            test_metrics = metrics(ansatz(s[~train], t[~train], coeff, degree), q[~train])
            row = {"degree": degree, "objective": objective}
            row.update({f"train_{k}": v for k, v in train_metrics.items()})
            row.update({f"test_{k}": v for k, v in test_metrics.items()})
            rows.append(row)
            saved[f"d{degree}_{objective}"] = coeff
    with open("iteration2_comparison.csv", "w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=rows[0].keys())
        writer.writeheader()
        writer.writerows(rows)
    np.savez("iteration2_coefficients.npz", **saved)
    best = min(rows, key=lambda row: row["test_rmse"])
    with open("iteration2_best.json", "w", encoding="utf-8") as handle:
        json.dump(best, handle, indent=2)

    fig, ax = plt.subplots(figsize=(6.4, 4.2), constrained_layout=True)
    for objective in ("weighted_logodds", "direct_q", "robust_q"):
        selected = [row for row in rows if row["objective"] == objective]
        ax.plot([row["degree"] for row in selected], [row["test_rmse"] for row in selected], marker="o", label=objective)
    ax.set(xticks=range(1, 5), xlabel="polynomial degree", ylabel="held-out RMSE", yscale="log")
    ax.grid(alpha=0.3)
    ax.legend()
    fig.savefig("iteration2_model_selection.png", dpi=180)
    plt.close(fig)
    print(json.dumps(best, indent=2))


if __name__ == "__main__":
    main()
