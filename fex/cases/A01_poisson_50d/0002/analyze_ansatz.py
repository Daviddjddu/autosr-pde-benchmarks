"""Reproducibly verify candidate ansatzes for the 50-D Dirichlet problem."""

from __future__ import annotations

import csv
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

DIMENSION = 50
SEED = 20261018
OUTDIR = Path(__file__).parent


def boundary_data(x: np.ndarray) -> np.ndarray:
    """Return g(x) = one half the squared Euclidean norm, row by row."""
    return 0.5 * np.sum(x**2, axis=-1)


def proposed_u(x: np.ndarray) -> np.ndarray:
    """Return the proposed exact solution."""
    return boundary_data(x)


def laplacian_proposed_u(x: np.ndarray) -> np.ndarray:
    """For u=sum_i x_i^2/2, each second coordinate derivative is one."""
    return np.full(x.shape[0], DIMENSION, dtype=float)


def product_bubble_laplacian(x: np.ndarray) -> np.ndarray:
    """Laplacian of product_i (1-x_i^2), a zero-boundary perturbation."""
    factors = 1.0 - x**2
    values = np.zeros(x.shape[0])
    for coordinate in range(DIMENSION):
        other_product = np.prod(np.delete(factors, coordinate, axis=1), axis=1)
        values -= 2.0 * other_product
    return values


def make_boundary_samples(rng: np.random.Generator, count: int) -> np.ndarray:
    """Generate points on the boundary by pinning one coordinate to +/- one."""
    x = rng.uniform(-1.0, 1.0, size=(count, DIMENSION))
    coordinate = rng.integers(0, DIMENSION, size=count)
    x[np.arange(count), coordinate] = rng.choice((-1.0, 1.0), size=count)
    return x


def main() -> None:
    rng = np.random.default_rng(SEED)
    interior = rng.uniform(-1.0, 1.0, size=(10_000, DIMENSION))
    boundary = make_boundary_samples(rng, 10_000)

    exact_residual = -laplacian_proposed_u(interior) + DIMENSION
    boundary_error = proposed_u(boundary) - boundary_data(boundary)

    # Iteration 1: radial quadratic A+B||x||^2.  PDE fixes B=1/2;
    # then exact agreement with g fixes A=0.
    radial_a = 0.0
    radial_b = 0.5
    radial_pde_error = abs(-2.0 * DIMENSION * radial_b + DIMENSION)

    # Iteration 2: a tempting boundary-preserving perturbation is invalid.
    bubble_lap = product_bubble_laplacian(interior)
    bubble_rms = float(np.sqrt(np.mean(bubble_lap**2)))
    bubble_max = float(np.max(np.abs(bubble_lap)))

    rows = [
        ("dimension", str(DIMENSION)),
        ("interior_samples", str(len(interior))),
        ("boundary_samples", str(len(boundary))),
        ("max_abs_PDE_residual_proposed", f"{np.max(np.abs(exact_residual)):.17g}"),
        ("max_abs_boundary_error_proposed", f"{np.max(np.abs(boundary_error)):.17g}"),
        ("radial_A", f"{radial_a:.17g}"),
        ("radial_B", f"{radial_b:.17g}"),
        ("radial_PDE_error", f"{radial_pde_error:.17g}"),
        ("bubble_laplacian_RMS", f"{bubble_rms:.17g}"),
        ("bubble_laplacian_max_abs", f"{bubble_max:.17g}"),
    ]
    with (OUTDIR / "diagnostics.csv").open("w", newline="") as csv_file:
        writer = csv.writer(csv_file)
        writer.writerow(("metric", "value"))
        writer.writerows(rows)

    figure, axes = plt.subplots(1, 2, figsize=(11, 4.2))
    axes[0].scatter(
        boundary_data(boundary), proposed_u(boundary), s=3, alpha=0.35,
        label=(
            r"$u=\frac{1}{2}\|x\|^2$; radial coefficients "
            r"$A=0$, $B=\frac{1}{2}$"
        ),
    )
    limits = [float(np.min(boundary_data(boundary))), float(np.max(boundary_data(boundary)))]
    axes[0].plot(limits, limits, "k--", linewidth=1)
    axes[0].set(
        xlabel=r"boundary data $g(x)$",
        ylabel=r"ansatz $u(x)$",
        title="Boundary parity",
    )
    axes[0].legend(fontsize=8)
    axes[1].hist(bubble_lap, bins=70, color="#cf6a32")
    axes[1].axvline(0.0, color="black", linestyle="--", linewidth=1)
    axes[1].set(
        xlabel="Laplacian of zero-boundary bubble",
        ylabel="count",
        title="Rejected zero-boundary bubble is not harmonic",
    )
    axes[1].ticklabel_format(axis="x", style="sci", scilimits=(-3, 3))
    figure.suptitle(
        r"50-D Poisson ansatz: $u(x)=\frac{1}{2}\sum_{i=1}^{50}x_i^2$"
    )
    figure.tight_layout()
    figure.savefig(OUTDIR / "diagnostics.png", dpi=180)


if __name__ == "__main__":
    main()
