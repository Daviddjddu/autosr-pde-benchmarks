"""Finite-volume/Markov-chain reference solve of the reduced committor PDE."""

from __future__ import annotations

import argparse
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import spsolve

T = 1.0 / 3.0
N_TRANSVERSE = 9
OUT = Path(__file__).resolve().parent


def solve(ns: int, nr: int, smax: float = 4.0, rmax: float = 10.0):
    s_grid = np.linspace(-smax, smax, ns)
    r_grid = np.linspace(0.0, rmax, nr)
    hs = s_grid[1] - s_grid[0]
    hr = r_grid[1] - r_grid[0]
    ss, rr = np.meshgrid(s_grid, r_grid, indexing="ij")
    potential = (ss**2 - 1.0) ** 2 + 0.3 * rr**2
    target_a = (potential <= 0.2) & (ss < 0.0)
    target_b = (potential <= 0.2) & (ss > 0.0)
    far_r = np.zeros_like(target_a)
    far_r[:, -1] = True
    fixed = target_a | target_b | far_r
    fixed_value = np.zeros_like(ss)
    fixed_value[target_b] = 1.0
    fixed_value[far_r] = 0.5

    index = -np.ones_like(ss, dtype=int)
    index[~fixed] = np.arange(np.count_nonzero(~fixed))
    rows: list[int] = []
    cols: list[int] = []
    data: list[float] = []
    rhs = np.zeros(np.count_nonzero(~fixed))

    def add_neighbor(row: int, ni: int, nj: int, rate: float) -> None:
        if rate == 0.0:
            return
        if fixed[ni, nj]:
            rhs[row] -= rate * fixed_value[ni, nj]
        else:
            rows.append(row)
            cols.append(index[ni, nj])
            data.append(rate)

    for i in range(ns):
        for j in range(nr - 1):
            if fixed[i, j]:
                continue
            row = index[i, j]
            total_rate = 0.0

            # Diffusion plus monotone upwind approximation of b_s d/ds.
            drift_s = -4.0 * s_grid[i] * (s_grid[i] ** 2 - 1.0)
            left = T / hs**2 + max(-drift_s, 0.0) / hs
            right = T / hs**2 + max(drift_s, 0.0) / hs
            if i > 0:  # reflecting/natural truncation at s=-smax
                add_neighbor(row, i - 1, j, left)
                total_rate += left
            if i + 1 < ns:  # reflecting/natural truncation at s=smax
                add_neighbor(row, i + 1, j, right)
                total_rate += right

            if j == 0:
                # Delta_radial f(0)=n f_rr(0), with an even ghost point.
                up = 2.0 * N_TRANSVERSE * T / hr**2
                add_neighbor(row, i, 1, up)
                total_rate += up
            else:
                drift_r = T * (N_TRANSVERSE - 1) / r_grid[j] - 0.6 * r_grid[j]
                down = T / hr**2 + max(-drift_r, 0.0) / hr
                up = T / hr**2 + max(drift_r, 0.0) / hr
                add_neighbor(row, i, j - 1, down)
                add_neighbor(row, i, j + 1, up)
                total_rate += down + up

            rows.append(row)
            cols.append(row)
            data.append(-total_rate)

    matrix = coo_matrix((data, (rows, cols)), shape=(rhs.size, rhs.size)).tocsr()
    solution = fixed_value.copy()
    solution[~fixed] = spsolve(matrix, rhs)
    return s_grid, r_grid, solution, potential


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--ns", type=int, default=321)
    parser.add_argument("--nr", type=int, default=241)
    parser.add_argument("--tag", default="fine")
    args = parser.parse_args()
    s, r, q, potential = solve(args.ns, args.nr)
    np.savez_compressed(OUT / f"reference_{args.tag}.npz", s=s, r=r, q=q, potential=potential)
    print(
        f"grid={args.ns}x{args.nr} q_range=({q.min():.8g},{q.max():.8g}) "
        f"symmetry_max={np.max(np.abs(q + q[::-1, :] - 1)):.6g}"
    )

    fig, ax = plt.subplots(figsize=(7.2, 4.8))
    levels = np.linspace(0.0, 1.0, 11)
    image = ax.contourf(s, r, q.T, levels=levels, cmap="coolwarm")
    ax.contour(s, r, potential.T, levels=[0.2], colors="black", linewidths=1.2)
    fig.colorbar(image, ax=ax, label="reference q")
    ax.set(xlabel=r"$s=x_1$", ylabel=r"$r=(\sum_{i=2}^{10}x_i^2)^{1/2}$")
    ax.set_title(f"Reduced-PDE reference ({args.ns} x {args.nr})")
    fig.tight_layout()
    fig.savefig(OUT / f"reference_{args.tag}.png", dpi=180)
    plt.close(fig)


if __name__ == "__main__":
    main()
