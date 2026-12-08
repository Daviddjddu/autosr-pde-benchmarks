"""Iteration 1: finite-volume reference and the geometry-only ansatz."""

import json

import matplotlib.pyplot as plt
import numpy as np

from common import ansatz, metrics, solve_reference


def main() -> None:
    ref = solve_reference(241)
    np.savez_compressed("reference.npz", **ref)
    active = ref["active"]
    pred = ansatz(ref["s"][active], ref["t"][active], np.array([0.0]), 0)
    result = metrics(pred, ref["q"][active])
    with open("iteration1_metrics.json", "w", encoding="utf-8") as handle:
        json.dump(result, handle, indent=2)
    fig, axes = plt.subplots(1, 3, figsize=(13, 4), constrained_layout=True)
    extent = (-0.5, 2.0, -1.5, 1.0)
    im0 = axes[0].imshow(ref["q"], origin="lower", extent=extent, aspect="equal", vmin=0, vmax=1)
    full_pred = np.full_like(ref["q"], np.nan)
    full_pred[active] = pred
    axes[1].imshow(full_pred, origin="lower", extent=extent, aspect="equal", vmin=0, vmax=1)
    im2 = axes[2].imshow(full_pred - ref["q"], origin="lower", extent=extent, aspect="equal", cmap="coolwarm", vmin=-0.5, vmax=0.5)
    for ax, title in zip(axes, ("finite-volume reference", "geometry-only ansatz", "ansatz - reference"), strict=True):
        ax.set_title(title)
        ax.set_xlabel("$x_2$")
        ax.set_ylabel("$x_1$")
    fig.colorbar(im0, ax=axes[:2], shrink=0.8)
    fig.colorbar(im2, ax=axes[2], shrink=0.8)
    fig.savefig("iteration1_fields.png", dpi=180)
    plt.close(fig)
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
