"""Check reference-grid sensitivity of the final constrained ansatz."""

import json

import numpy as np

from common import ansatz, metrics, solve_reference


def main() -> None:
    coeff = np.load("final_coefficients.npy")
    output = {}
    for n in (161, 241, 321):
        ref = np.load("reference.npz") if n == 241 else solve_reference(n)
        active = ref["active"]
        s, t, q = ref["s"][active], ref["t"][active], ref["q"][active]
        # Remove a two-cell annulus where staircase representation of a circle
        # is the leading discretization error.
        h = 2.5 / (n - 1)
        da = np.sqrt((s + 0.57) ** 2 + (t - 1.43) ** 2) - 0.3
        db = np.sqrt((s - 0.56) ** 2 + (t - 0.044) ** 2) - 0.3
        stable = (da > 2 * h) & (db > 2 * h)
        output[str(n)] = metrics(ansatz(s[stable], t[stable], coeff, 4), q[stable])
    with open("grid_sensitivity.json", "w", encoding="utf-8") as handle:
        json.dump(output, handle, indent=2)
    print(json.dumps(output, indent=2))


if __name__ == "__main__":
    main()
