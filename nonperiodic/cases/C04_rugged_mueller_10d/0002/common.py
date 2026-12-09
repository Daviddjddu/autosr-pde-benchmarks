"""Shared numerical reference and constrained ansatz utilities.

All coordinates in this problem use the nondimensional units of problem.md.
"""

from __future__ import annotations

import numpy as np
from scipy import sparse
from scipy.sparse.linalg import spsolve

TDIFF = 40.0
LIMS = (-1.5, 1.0, -0.5, 2.0)
RHO = 0.3
CA = (-0.57, 1.43)
CB = (0.56, 0.044)


def potential(s: np.ndarray, t: np.ndarray) -> np.ndarray:
    a = np.array([-1.0, -1.0, -6.5, 0.7])
    b = np.array([0.0, 0.0, 11.0, 0.6])
    c = np.array([-10.0, -10.0, -6.5, 0.7])
    d = np.array([-200.0, -100.0, -170.0, 15.0])
    x = np.array([1.0, 0.0, -0.5, -1.0])
    y = np.array([0.0, 0.5, 1.5, 1.0])
    out = np.zeros(np.broadcast_shapes(np.shape(s), np.shape(t)))
    for aj, bj, cj, dj, xj, yj in zip(a, b, c, d, x, y, strict=True):
        ds, dt = s - xj, t - yj
        out += dj * np.exp(aj * ds**2 + bj * ds * dt + cj * dt**2)
    out += 9.0 * np.sin(10.0 * np.pi * s) * np.sin(10.0 * np.pi * t)
    return out


def grad_potential(s: np.ndarray, t: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    a = np.array([-1.0, -1.0, -6.5, 0.7])
    b = np.array([0.0, 0.0, 11.0, 0.6])
    c = np.array([-10.0, -10.0, -6.5, 0.7])
    d = np.array([-200.0, -100.0, -170.0, 15.0])
    x = np.array([1.0, 0.0, -0.5, -1.0])
    y = np.array([0.0, 0.5, 1.5, 1.0])
    vs = np.zeros(np.broadcast_shapes(np.shape(s), np.shape(t)))
    vt = np.zeros_like(vs)
    for aj, bj, cj, dj, xj, yj in zip(a, b, c, d, x, y, strict=True):
        ds, dt = s - xj, t - yj
        term = dj * np.exp(aj * ds**2 + bj * ds * dt + cj * dt**2)
        vs += term * (2.0 * aj * ds + bj * dt)
        vt += term * (bj * ds + 2.0 * cj * dt)
    vs += 90.0 * np.pi * np.cos(10.0 * np.pi * s) * np.sin(10.0 * np.pi * t)
    vt += 90.0 * np.pi * np.sin(10.0 * np.pi * s) * np.cos(10.0 * np.pi * t)
    return vs, vt


def flat_coordinate(x: np.ndarray, lo: float, hi: float, width: float) -> np.ndarray:
    """C2 monotone coordinate equal to x centrally and flat at lo/hi."""
    x = np.asarray(x)
    out = x.copy()
    left = x < lo + width
    z = (x[left] - lo) / width
    integ = z**6 - 3.0 * z**5 + 2.5 * z**4
    out[left] = lo + 0.5 * width + width * integ
    right = x > hi - width
    z = (hi - x[right]) / width
    integ = z**6 - 3.0 * z**5 + 2.5 * z**4
    out[right] = hi - 0.5 * width - width * integ
    return out


def mapped_coordinates(s: np.ndarray, t: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    return flat_coordinate(s, -1.5, 1.0, 0.1), flat_coordinate(t, -0.5, 2.0, 0.2)


def monomial_powers(degree: int) -> list[tuple[int, int]]:
    return [(i, total - i) for total in range(degree + 1) for i in range(total + 1)]


def design(s: np.ndarray, t: np.ndarray, degree: int) -> np.ndarray:
    ss, tt = mapped_coordinates(np.asarray(s), np.asarray(t))
    z, w = (ss + 0.25) / 1.25, (tt - 0.75) / 1.25
    return np.column_stack([z**i * w**j for i, j in monomial_powers(degree)])


def geometric_factors(s: np.ndarray, t: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    ss, tt = mapped_coordinates(np.asarray(s), np.asarray(t))
    pa = (ss - CA[0]) ** 2 + (tt - CA[1]) ** 2 - RHO**2
    pb = (ss - CB[0]) ** 2 + (tt - CB[1]) ** 2 - RHO**2
    return pa, pb


def ansatz(s: np.ndarray, t: np.ndarray, coeff: np.ndarray, degree: int) -> np.ndarray:
    pa, pb = geometric_factors(s, t)
    f = design(s, t, degree) @ coeff
    # Stable evaluation of pa*exp(f)/(pa*exp(f)+pb).
    logodds = np.log(np.maximum(pa, 1e-300)) - np.log(np.maximum(pb, 1e-300)) + f
    return 1.0 / (1.0 + np.exp(-np.clip(logodds, -700.0, 700.0)))


def domain_masks(s: np.ndarray, t: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    ina = (s - CA[0]) ** 2 + (t - CA[1]) ** 2 <= RHO**2
    inb = (s - CB[0]) ** 2 + (t - CB[1]) ** 2 <= RHO**2
    return ~(ina | inb), ina, inb


def solve_reference(n: int = 241) -> dict[str, np.ndarray]:
    """Finite-volume solution of div(exp(-V/T) grad(q))=0 on a cut-cell grid."""
    s1 = np.linspace(LIMS[0], LIMS[1], n)
    t1 = np.linspace(LIMS[2], LIMS[3], n)
    s, t = np.meshgrid(s1, t1, indexing="ij")
    active, ina, inb = domain_masks(s, t)
    v = potential(s, t)
    index = -np.ones((n, n), dtype=int)
    index[active] = np.arange(active.sum())
    rows, cols, vals = [], [], []
    rhs = np.zeros(active.sum())
    for i, j in np.argwhere(active):
        k = index[i, j]
        neigh = []
        for di, dj in ((-1, 0), (1, 0), (0, -1), (0, 1)):
            ii, jj = i + di, j + dj
            if 0 <= ii < n and 0 <= jj < n:
                neigh.append((ii, jj, -0.5 * (v[i, j] + v[ii, jj]) / TDIFF))
        maxlog = max(item[2] for item in neigh)
        diag = 0.0
        for ii, jj, logc in neigh:
            cface = np.exp(max(logc - maxlog, -745.0))
            diag += cface
            if active[ii, jj]:
                rows.append(k)
                cols.append(index[ii, jj])
                vals.append(-cface)
            elif inb[ii, jj]:
                rhs[k] += cface
        rows.append(k)
        cols.append(k)
        vals.append(diag)
    mat = sparse.csr_matrix((vals, (rows, cols)), shape=(active.sum(), active.sum()))
    sol = spsolve(mat, rhs)
    q = np.full((n, n), np.nan)
    q[active], q[ina], q[inb] = sol, 0.0, 1.0
    return {"s1": s1, "t1": t1, "s": s, "t": t, "q": q, "active": active, "ina": ina, "inb": inb}


def metrics(pred: np.ndarray, true: np.ndarray) -> dict[str, float]:
    err = pred - true
    return {
        "rmse": float(np.sqrt(np.mean(err**2))),
        "mae": float(np.mean(np.abs(err))),
        "max_abs": float(np.max(np.abs(err))),
        "r2": float(1.0 - np.sum(err**2) / np.sum((true - np.mean(true)) ** 2)),
    }


def pde_residual(
    s: np.ndarray, t: np.ndarray, coeff: np.ndarray, degree: int, step: float = 2e-4
) -> tuple[np.ndarray, np.ndarray]:
    q0 = ansatz(s, t, coeff, degree)
    qsp, qsm = ansatz(s + step, t, coeff, degree), ansatz(s - step, t, coeff, degree)
    qtp, qtm = ansatz(s, t + step, coeff, degree), ansatz(s, t - step, coeff, degree)
    qs, qt = (qsp - qsm) / (2 * step), (qtp - qtm) / (2 * step)
    lap = (qsp + qsm + qtp + qtm - 4 * q0) / step**2
    vs, vt = grad_potential(s, t)
    residual = TDIFF * lap - vs * qs - vt * qt
    scale = TDIFF * (np.abs(lap) + 1.0) + np.abs(vs * qs) + np.abs(vt * qt)
    return residual, residual / scale
