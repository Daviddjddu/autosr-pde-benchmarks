"""Create diagnostics for the final coefficient vector selected by the trade-off sweep."""

import csv
import json
import textwrap

import matplotlib.pyplot as plt
import numpy as np

from common import ansatz, metrics
from iteration3 import collocation_points, constraint_audit, summarize_pde


def main() -> None:
    coeff = np.load("final_coefficients.npy")
    data = np.load("reference.npz")
    active = data["active"]
    s, t, q = data["s"][active], data["t"][active], data["q"][active]
    pred = ansatz(s, t, coeff, 4)
    sc, tc = collocation_points()
    report = metrics(pred, q)
    report.update(summarize_pde(sc, tc, coeff, 4))
    report.update(constraint_audit(coeff, 4))
    with open("final_diagnostics.json", "w", encoding="utf-8") as handle:
        json.dump({"coefficients": coeff.tolist(), "metrics": report}, handle, indent=2)

    order = np.argsort(np.abs(pred - q))[::-1][:25]
    with open("worst_cases.csv", "w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle)
        writer.writerow(("x1", "x2", "reference_q", "ansatz_q", "error"))
        writer.writerows(zip(s[order], t[order], q[order], pred[order], (pred - q)[order], strict=True))

    coeff_text = ", ".join(f"{value:.4f}" for value in coeff)
    annotation = "$q=p_Ae^{P_4}/(p_Ae^{P_4}+p_B)$\n$c_{0:14}=$ " + "\n".join(textwrap.wrap(coeff_text, 60))
    fig, axes = plt.subplots(1, 2, figsize=(12, 5.2), constrained_layout=True)
    axes[0].scatter(q[::7], pred[::7], s=3, alpha=0.25)
    axes[0].plot([0, 1], [0, 1], "k--", lw=1)
    axes[0].text(0.02, 0.98, annotation, transform=axes[0].transAxes, va="top", fontsize=7.5)
    axes[0].set(xlabel="finite-volume reference", ylabel="ansatz", title="Final ansatz parity")
    axes[1].scatter(q[::7], (pred - q)[::7], s=3, alpha=0.25)
    axes[1].axhline(0.0, color="k", ls="--", lw=1)
    axes[1].set(xlabel="finite-volume reference", ylabel="ansatz - reference", title="Final residuals")
    fig.savefig("iteration3_parity_residuals.png", dpi=180)
    plt.close(fig)

    full_pred = np.full_like(data["q"], np.nan)
    full_pred[active] = pred
    fig, axes = plt.subplots(1, 3, figsize=(13, 4), constrained_layout=True)
    extent = (-0.5, 2.0, -1.5, 1.0)
    axes[0].imshow(data["q"], origin="lower", extent=extent, aspect="equal", vmin=0, vmax=1)
    axes[1].imshow(full_pred, origin="lower", extent=extent, aspect="equal", vmin=0, vmax=1)
    err_image = full_pred - data["q"]
    vmax = np.nanmax(np.abs(err_image))
    image = axes[2].imshow(err_image, origin="lower", extent=extent, aspect="equal", cmap="coolwarm", vmin=-vmax, vmax=vmax)
    for ax, title in zip(axes, ("reference", "final ansatz", "error"), strict=True):
        ax.set(title=title, xlabel="$x_2$", ylabel="$x_1$")
    fig.colorbar(image, ax=axes[2], shrink=0.8)
    fig.savefig("final_fields.png", dpi=180)
    plt.close(fig)
    print(json.dumps(report, indent=2))


if __name__ == "__main__":
    main()
