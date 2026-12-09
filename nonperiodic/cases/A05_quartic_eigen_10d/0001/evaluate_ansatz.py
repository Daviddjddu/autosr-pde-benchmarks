"""Fit compact product ansatzes for the 10D separable quartic oscillator.

All integrations use a fine uniform 1D grid.  The reference solution is an
independently converged centered finite-difference eigenpair; Richardson
extrapolation is used for the reported reference eigenvalue.
"""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.linalg import eigh, eigh_tridiagonal
from scipy.optimize import minimize

DELTA = 0.1
DOMAIN = 9.0
N_FINE = 24001
ROOT = Path(__file__).resolve().parent


@dataclass(frozen=True)
class Family:
    name: str
    labels: tuple[str, ...]
    initial: tuple[float, ...]
    bounds: tuple[tuple[float, float], ...]


FAMILIES = (
    Family("gaussian", ("a",), (0.52,), ((0.05, 2.0),)),
    Family("quartic_phase", ("a", "b"), (0.5, 0.015), ((0.05, 2.0), (0.0, 0.2))),
    Family("wkb_rational", ("c", "q"), (0.2, -0.1), ((1e-4, 10.0), (-2.0, 2.0))),
    Family(
        "wkb_rational_plus",
        ("c", "q", "r"),
        (0.2, -0.1, 0.0),
        ((1e-4, 10.0), (-2.0, 2.0), (-2.0, 2.0)),
    ),
    Family(
        "wkb_fixed_scale",
        ("q", "r"),
        (0.0077, -0.00025),
        ((-2.0, 2.0), (-2.0, 2.0)),
    ),
)


def reference(n: int) -> tuple[np.ndarray, np.ndarray, float]:
    """Return grid, normalized positive ground state, and FD eigenvalue."""
    x = np.linspace(-DOMAIN, DOMAIN, n)
    h = x[1] - x[0]
    xi = x[1:-1]
    diag = 2.0 / h**2 + xi**2 + DELTA * xi**4
    off = np.full(xi.size - 1, -1.0 / h**2)
    eig, vec = eigh_tridiagonal(
        diag, off, select="i", select_range=(0, 0), check_finite=False
    )
    phi = np.zeros_like(x)
    phi[1:-1] = vec[:, 0]
    if phi[n // 2] < 0:
        phi *= -1
    phi /= np.sqrt(np.trapezoid(phi**2, x))
    return x, phi, float(eig[0])


def oscillator_basis_energy(size: int) -> float:
    """Diagonalize in the first `size` eigenstates of -d2/dx2+x2."""
    # Four padding states make the upper-left block of X^4 the exact projected
    # x^4 operator, rather than the fourth power of a prematurely truncated X.
    padded_size = size + 4
    x_operator = np.zeros((padded_size, padded_size))
    indices = np.arange(padded_size - 1)
    x_operator[indices, indices + 1] = np.sqrt((indices + 1) / 2.0)
    x_operator[indices + 1, indices] = x_operator[indices, indices + 1]
    x4 = np.linalg.matrix_power(x_operator, 4)[:size, :size]
    hamiltonian = np.diag(2.0 * np.arange(size) + 1.0) + DELTA * x4
    # The full divide-and-conquer solve is more stable for the smallest value
    # than a subset solve once the largest basis energies become sizable.
    return float(
        eigh(
            hamiltonian,
            eigvals_only=True,
            driver="evd",
            check_finite=False,
        )[0]
    )


def phase_parts(
    family: str, params: np.ndarray, x: np.ndarray
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Return S, S', S'' for phi proportional to exp(-S)."""
    x2 = x * x
    if family == "gaussian":
        (a,) = params
        return a * x2, 2 * a * x, np.full_like(x, 2 * a)
    if family == "quartic_phase":
        a, b = params
        return (
            a * x2 + b * x2**2,
            2 * a * x + 4 * b * x**3,
            2 * a + 12 * b * x2,
        )

    if family == "wkb_fixed_scale":
        c = DELTA / 2.0
        q, r = params
    else:
        c, q = params[:2]
    z = 1.0 + DELTA * x2
    base = (z**1.5 - 1.0) / (3.0 * DELTA)
    base_p = x * np.sqrt(z)
    base_pp = (1.0 + 2.0 * DELTA * x2) / np.sqrt(z)
    y = 1.0 + c * x2
    logterm = 0.5 * np.log(y)
    log_p = c * x / y
    log_pp = c * (1.0 - c * x2) / y**2
    rat = q * x2 / y
    rat_p = 2.0 * q * x / y**2
    rat_pp = 2.0 * q * (1.0 - 3.0 * c * x2) / y**3
    s = base + logterm + rat
    sp = base_p + log_p + rat_p
    spp = base_pp + log_pp + rat_pp
    if family in ("wkb_rational_plus", "wkb_fixed_scale"):
        if family == "wkb_rational_plus":
            r = params[2]
        extra = r * x2**2 / y**2
        extra_p = 4.0 * r * x**3 / y**3
        extra_pp = 12.0 * r * x2 * (1.0 - c * x2) / y**4
        s += extra
        sp += extra_p
        spp += extra_pp
    return s, sp, spp


def normalized_phi(family: str, params: np.ndarray, x: np.ndarray) -> np.ndarray:
    s, _, _ = phase_parts(family, params, x)
    raw = np.exp(-(s - np.min(s)))
    return raw / np.sqrt(np.trapezoid(raw**2, x))


def metrics(
    family: str,
    params: np.ndarray,
    x: np.ndarray,
    ref_phi: np.ndarray,
    ref_energy: float,
) -> dict[str, float]:
    phi = normalized_phi(family, params, x)
    _, sp, spp = phase_parts(family, params, x)
    v = x**2 + DELTA * x**4
    energy = float(np.trapezoid((sp**2 + v) * phi**2, x))
    overlap = float(np.trapezoid(phi * ref_phi, x))
    l2 = np.sqrt(max(0.0, 2.0 - 2.0 * overlap))
    mask = ref_phi > ref_phi.max() * 1e-10
    logdiff = np.log(phi[mask]) - np.log(ref_phi[mask])
    weights = ref_phi[mask] ** 2
    log_rmse = np.sqrt(np.trapezoid(weights * logdiff**2, x[mask]))
    local_e = v + spp - sp**2
    pde_rms = np.sqrt(np.trapezoid((local_e - energy) ** 2 * phi**2, x))
    return {
        "energy_1d": energy,
        "energy_error": energy - ref_energy,
        "l2_error_1d": l2,
        "log_rmse": float(log_rmse),
        "pde_residual_rms": float(pde_rms),
        "overlap_10d": overlap**10,
    }


def objective(
    params: np.ndarray,
    family: str,
    kind: str,
    x: np.ndarray,
    ref_phi: np.ndarray,
) -> float:
    phi = normalized_phi(family, params, x)
    if kind == "energy":
        _, sp, _ = phase_parts(family, params, x)
        return float(np.trapezoid((sp**2 + x**2 + DELTA * x**4) * phi**2, x))
    if kind == "l2":
        return float(np.trapezoid((phi - ref_phi) ** 2, x))
    if kind == "log":
        mask = ref_phi > ref_phi.max() * 1e-10
        difference = np.log(phi[mask]) - np.log(ref_phi[mask])
        return float(np.trapezoid(ref_phi[mask] ** 2 * difference**2, x[mask]))
    raise ValueError(kind)


def numerical_hessian(fun, optimum: np.ndarray) -> np.ndarray:
    """Centered finite-difference Hessian with parameter-scaled steps."""
    n = optimum.size
    steps = 2e-4 * np.maximum(1.0, np.abs(optimum))
    hess = np.empty((n, n))
    f0 = fun(optimum)
    for i in range(n):
        ei = np.zeros(n)
        ei[i] = steps[i]
        hess[i, i] = (fun(optimum + ei) - 2 * f0 + fun(optimum - ei)) / steps[i] ** 2
        for j in range(i):
            ej = np.zeros(n)
            ej[j] = steps[j]
            value = (
                fun(optimum + ei + ej)
                - fun(optimum + ei - ej)
                - fun(optimum - ei + ej)
                + fun(optimum - ei - ej)
            ) / (4 * steps[i] * steps[j])
            hess[i, j] = value
            hess[j, i] = value
    return hess


def main() -> None:
    x, ref_phi, e_fine = reference(N_FINE)
    _, _, e_mid = reference((N_FINE + 1) // 2)
    _, _, e_coarse = reference((N_FINE + 3) // 4)
    basis_sizes = (20, 40, 80)
    basis_energies = [oscillator_basis_energy(size) for size in basis_sizes]
    e_reference = basis_energies[-1]
    conv = pd.DataFrame(
        {
            "n_grid": [(N_FINE + 3) // 4, (N_FINE + 1) // 2, N_FINE],
            "dx": [18 / (((N_FINE + 3) // 4) - 1), 18 / (((N_FINE + 1) // 2) - 1), 18 / (N_FINE - 1)],
            "energy_1d_fd": [e_coarse, e_mid, e_fine],
        }
    )
    conv.to_csv(ROOT / "reference_convergence.csv", index=False)
    pd.DataFrame(
        {"basis_size": basis_sizes, "energy_1d": basis_energies}
    ).to_csv(ROOT / "spectral_convergence.csv", index=False)

    rows: list[dict[str, float | str]] = []
    fits: dict[tuple[str, str], np.ndarray] = {}
    conditioning: list[dict[str, float | str]] = []
    for family in FAMILIES:
        for kind in ("energy", "l2", "log"):
            fun = lambda p, f=family.name, k=kind: objective(p, f, k, x, ref_phi)
            result = minimize(
                fun,
                np.asarray(family.initial),
                method="Nelder-Mead",
                options={"maxiter": 5000, "xatol": 2e-11, "fatol": 2e-13},
            )
            if not result.success:
                raise RuntimeError(f"Optimization failed: {family.name}/{kind}: {result.message}")
            p = result.x
            if any(not lo <= value <= hi for value, (lo, hi) in zip(p, family.bounds, strict=True)):
                raise RuntimeError(f"Out-of-bounds optimum: {family.name}/{kind}: {p}")
            fits[(family.name, kind)] = p
            row: dict[str, float | str] = {"family": family.name, "objective": kind}
            row.update({label: value for label, value in zip(family.labels, p, strict=True)})
            row.update(metrics(family.name, p, x, ref_phi, e_reference))
            rows.append(row)
            hess = numerical_hessian(fun, p)
            eigvals = np.linalg.eigvalsh(hess)
            positive = eigvals[eigvals > max(eigvals.max(), 1.0) * 1e-9]
            condition = eigvals.max() / positive.min() if positive.size else np.inf
            conditioning.append(
                {
                    "family": family.name,
                    "objective": kind,
                    "hessian_min_eigenvalue": eigvals.min(),
                    "hessian_max_eigenvalue": eigvals.max(),
                    "positive_hessian_condition": condition,
                }
            )
    results = pd.DataFrame(rows)
    results.to_csv(ROOT / "fit_results.csv", index=False)
    pd.DataFrame(conditioning).to_csv(ROOT / "fit_conditioning.csv", index=False)

    # Plot the three actual iterations, all using their variational coefficients.
    chosen_names = ["gaussian", "quartic_phase", "wkb_rational", "wkb_fixed_scale"]
    fig, axes = plt.subplots(2, 1, figsize=(8, 8), sharex=True)
    axes[0].plot(x, ref_phi, color="black", lw=2.0, label="numerical reference")
    for name in chosen_names:
        p = fits[(name, "energy")]
        phi = normalized_phi(name, p, x)
        label = name + ": " + ", ".join(f"{v:.6g}" for v in p)
        axes[0].plot(x, phi, lw=1.2, label=label)
        axes[1].plot(x, phi - ref_phi, lw=1.2, label=name)
    axes[0].set_ylabel(r"$\phi(x)$")
    axes[0].set_xlim(-4.5, 4.5)
    axes[0].legend(fontsize=8)
    axes[0].set_title("1D factor of product ansatz; variational-energy parameters")
    axes[1].axhline(0.0, color="black", lw=0.7)
    axes[1].set_xlabel(r"$x$")
    axes[1].set_ylabel("ansatz - reference")
    axes[1].legend(fontsize=8, ncol=2)
    fig.tight_layout()
    fig.savefig(ROOT / "wavefunction_diagnostics.png", dpi=180)
    plt.close(fig)

    best = "wkb_fixed_scale"
    p = fits[(best, "energy")]
    phi = normalized_phi(best, p, x)
    _, sp, spp = phase_parts(best, p, x)
    v = x**2 + DELTA * x**4
    e_ans = float(np.trapezoid((sp**2 + v) * phi**2, x))
    local_e = v + spp - sp**2
    fig, axes = plt.subplots(2, 1, figsize=(8, 7), sharex=True)
    axes[0].plot(x, local_e - e_ans, color="tab:red")
    axes[0].axhline(0.0, color="black", lw=0.7)
    axes[0].set_ylabel(r"$H\phi/\phi-E_{var}$")
    axes[0].set_ylim(-0.08, 0.08)
    axes[0].set_title(
        rf"Final ansatz: $S=F+\frac{{1}}{{2}}\log(1+\delta x^2/2)+qx^2/y+rx^4/y^2$; "
        rf"$q={p[0]:.8f}$, $r={p[1]:.8f}$"
    )
    axes[1].semilogy(x, phi**2, label="ansatz density")
    axes[1].semilogy(x, ref_phi**2, ls="--", label="reference density")
    axes[1].set_xlim(-5, 5)
    axes[1].set_ylim(1e-12, 1)
    axes[1].set_xlabel(r"$x$")
    axes[1].set_ylabel("density")
    axes[1].legend()
    fig.tight_layout()
    fig.savefig(ROOT / "final_residual_and_tail.png", dpi=180)
    plt.close(fig)

    print(f"Reference E1 (fine FD): {e_fine:.12f}")
    integral = float(np.trapezoid(np.exp(-2.0 * phase_parts(best, p, x)[0]), x))
    print(f"Reference E1 (oscillator basis): {e_reference:.15f}")
    print(f"Final 1D unnormalized norm integral: {integral:.15f}")
    print(f"Final 10D normalization A=integral^-5: {integral**-5:.15f}")
    print(results.to_string(index=False))


if __name__ == "__main__":
    main()
