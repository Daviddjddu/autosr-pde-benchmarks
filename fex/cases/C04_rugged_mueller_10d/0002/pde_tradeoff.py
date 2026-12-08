"""Final sweep over the PDE-vs-reference fitting weight."""

import json

import matplotlib.pyplot as plt
import numpy as np
from scipy.optimize import least_squares

from common import ansatz, metrics
from iteration3 import collocation_points, scaled_pde, summarize_pde


def main() -> None:
    data = np.load("reference.npz")
    active = data["active"]
    s, t, q = data["s"][active], data["t"][active], data["q"][active]
    direct = np.load("iteration2_coefficients.npz")["d4_direct_q"]
    sc, tc = collocation_points()
    anchor = np.arange(s.size) % 6 == 0
    output = {}
    candidates = {}
    for weight in (0.02, 0.04, 0.08, 0.16):
        def objective(c: np.ndarray, weight: float = weight) -> np.ndarray:
            data_error = ansatz(s[anchor], t[anchor], c, 4) - q[anchor]
            return np.concatenate((data_error, weight * scaled_pde(sc, tc, c, 4)))

        fit = least_squares(
            objective,
            direct,
            loss="soft_l1",
            f_scale=0.03,
            max_nfev=160,
            xtol=2e-10,
            ftol=2e-10,
            gtol=2e-10,
        )
        if not fit.success:
            raise RuntimeError(fit.message)
        label = f"{weight:.2f}"
        candidates[label] = fit.x
        output[label] = metrics(ansatz(s, t, fit.x, 4), q)
        output[label].update(summarize_pde(sc, tc, fit.x, 4))

    # Knee selection: smallest PDE residual subject to less than 10% degradation
    # from the best quartic reference RMSE.
    limit = 1.10 * metrics(ansatz(s, t, direct, 4), q)["rmse"]
    feasible = [key for key, value in output.items() if value["rmse"] <= limit]
    selected = min(feasible, key=lambda key: output[key]["pde_scaled_rms"])
    np.save("final_coefficients.npy", candidates[selected])
    report = {"selected_weight": selected, "rmse_limit": limit, "models": output}
    with open("pde_tradeoff.json", "w", encoding="utf-8") as handle:
        json.dump(report, handle, indent=2)

    fig, ax = plt.subplots(figsize=(5.8, 4.4), constrained_layout=True)
    for label, values in output.items():
        ax.scatter(values["rmse"], values["pde_scaled_rms"], s=45)
        ax.annotate(label, (values["rmse"], values["pde_scaled_rms"]), xytext=(4, 4), textcoords="offset points")
    ax.set(xlabel="reference RMSE", ylabel="scaled PDE residual RMS", title="PDE/data trade-off (labels are PDE weights)")
    ax.grid(alpha=0.3)
    fig.savefig("pde_tradeoff.png", dpi=180)
    plt.close(fig)
    print(json.dumps(report, indent=2))


if __name__ == "__main__":
    main()
