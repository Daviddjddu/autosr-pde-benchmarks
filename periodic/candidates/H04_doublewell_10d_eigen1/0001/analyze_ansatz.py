"""Reproducible spectral reference and three variational ansatz tests.

All one-dimensional functions are normalized so their mean squared value on
[0, 2*pi] is one.  The ten-dimensional normalization in the problem then
follows automatically for their product.
"""
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from scipy.linalg import eigh
from scipy.optimize import minimize

OUT = Path(__file__).parent
TWO_PI = 2 * np.pi
NGRID = 16384
GRID = np.arange(NGRID) * TWO_PI / NGRID


def spectral_ground(a, m=24):
    """Return lowest eigenpair in exp(i*2*n*x) Fourier basis."""
    n = np.arange(-m, m + 1)
    h = np.diag((2 * n) ** 2.0)
    h += np.diag(np.full(2 * m, a / 2), 1)
    h += np.diag(np.full(2 * m, a / 2), -1)
    vals, vecs = eigh(h)
    # eigh returns a Euclidean-normalized coefficient vector, which is also
    # mean-square normalization of the associated Fourier series.
    return vals[0], n, vecs[:, 0]


def eval_fourier(n, coeff, x):
    u = np.real(np.exp(2j * np.outer(x, n)) @ coeff)
    # Remove an arbitrary eigenvector sign to make overlap conventions clear.
    return u if u[0] > 0 else -u


def ansatz_u(x, pars):
    b, c = pars
    u = np.exp(-b * np.cos(2 * x) - c * np.cos(4 * x))
    return u / np.sqrt(np.mean(u * u))


def local_energy(x, a, pars):
    b, c = pars
    fp = 2 * b * np.sin(2 * x) + 4 * c * np.sin(4 * x)
    fpp = 4 * b * np.cos(2 * x) + 16 * c * np.cos(4 * x)
    return -fpp - fp * fp + a * np.cos(2 * x)


def energy_and_residual(a, pars):
    u = ansatz_u(GRID, pars)
    weights = u * u
    loc = local_energy(GRID, a, pars)
    energy = np.mean(weights * loc)
    rms_residual = np.sqrt(np.mean(weights * (loc - energy) ** 2))
    return energy, rms_residual


def fit(a, two_harmonics):
    # A single harmonic is represented by fixing c=0; two harmonics are
    # optimized directly using the normalized Rayleigh quotient.
    if not two_harmonics:
        opt = minimize(lambda z: energy_and_residual(a, (z[0], 0.0))[0], [a / 8], method="BFGS", tol=1e-13)
        return np.array([opt.x[0], 0.0])
    opt = minimize(lambda z: energy_and_residual(a, z)[0], [a / 8, -a * a / 512], method="BFGS", tol=1e-13)
    if not opt.success and np.linalg.norm(opt.jac) > 1e-7:
        raise RuntimeError(opt.message)
    return opt.x


def main():
    amplitudes = [1.5, 0.2]
    ref = {a: spectral_ground(a) for a in amplitudes}
    lam_exact = ref[1.5][0] + 9 * ref[0.2][0]
    records = []
    all_fits = {}

    for label, two in [("constant", None), ("exp_cos2", False), ("exp_cos2_cos4", True)]:
        fits = {}
        for a in amplitudes:
            pars = np.array([0.0, 0.0]) if two is None else fit(a, two)
            e, rr = energy_and_residual(a, pars)
            eps, n, co = ref[a]
            ue = eval_fourier(n, co, GRID)
            ua = ansatz_u(GRID, pars)
            overlap = np.mean(ue * ua)
            fits[a] = (pars, e, rr, overlap * overlap)
        total_e = fits[1.5][1] + 9 * fits[0.2][1]
        # Each coordinate local-energy fluctuation has zero weighted mean.
        total_rms = np.sqrt(fits[1.5][2] ** 2 + 9 * fits[0.2][2] ** 2)
        fidelity = fits[1.5][3] * fits[0.2][3] ** 9
        records.append((label, total_e, total_e - lam_exact, total_rms, fidelity, fits))
        all_fits[label] = fits

    # Spectral convergence validates the reference values.
    conv = []
    for m in range(2, 19):
        e15 = spectral_ground(1.5, m)[0]
        e02 = spectral_ground(0.2, m)[0]
        conv.append((m, e15 + 9 * e02, abs(e15 + 9 * e02 - lam_exact)))

    with open(OUT / "results.tsv", "w") as f:
        f.write("model\tlambda\tenergy_error\tweighted_rms_residual\t10d_fidelity\tb_1.5\tc_1.5\tb_0.2\tc_0.2\n")
        for label, etot, err, rms, fid, fits in records:
            p15, p02 = fits[1.5][0], fits[0.2][0]
            f.write(f"{label}\t{etot:.15g}\t{err:.15g}\t{rms:.15g}\t{fid:.15g}\t{p15[0]:.15g}\t{p15[1]:.15g}\t{p02[0]:.15g}\t{p02[1]:.15g}\n")
    with open(OUT / "spectral_convergence.tsv", "w") as f:
        f.write("fourier_half_bandwidth\tlambda\tabs_error_vs_M24\n")
        f.writelines(f"{m}\t{e:.15g}\t{err:.15g}\n" for m, e, err in conv)

    print(f"reference lambda = {lam_exact:.15g}")
    for a in amplitudes:
        print(f"a={a}: epsilon={ref[a][0]:.15g}")
    for row in records:
        print(row[:5])

    plt.style.use("seaborn-v0_8-whitegrid")
    fig, ax = plt.subplots(figsize=(6.2, 4.0))
    mm, _, ee = zip(*conv)
    ax.semilogy(mm, ee, "o-")
    ax.set(xlabel="Fourier half-bandwidth M", ylabel="|lambda(M) - lambda(24)|", title="Spectral-reference convergence")
    fig.tight_layout()
    fig.savefig(OUT / "spectral_convergence.png", dpi=180)
    plt.close(fig)

    # Profiles use the final ansatz and exact Fourier reference.
    fig, axes = plt.subplots(1, 2, figsize=(9.2, 3.6), sharey=False)
    for ax, a in zip(axes, amplitudes):
        eps, n, co = ref[a]
        exact = eval_fourier(n, co, GRID)
        pars = all_fits["exp_cos2_cos4"][a][0]
        approx = ansatz_u(GRID, pars)
        ax.plot(GRID, exact, label="Fourier reference", lw=2)
        ax.plot(GRID, approx, "--", label=fr"$e^{{-{pars[0]:.5g}\cos 2x-{pars[1]:.5g}\cos 4x}}$", lw=1.7)
        ax.set(xlim=(0, TWO_PI), xlabel="x", ylabel="normalized u(x)", title=fr"a={a}, epsilon={eps:.8f}")
        ax.legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(OUT / "one_dimensional_profiles.png", dpi=180)
    plt.close(fig)


if __name__ == "__main__":
    main()
