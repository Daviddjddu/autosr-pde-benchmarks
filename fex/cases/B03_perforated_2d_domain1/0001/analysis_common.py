"""Domain-aware sampling and exact fields for the perforated Poisson problem."""

from __future__ import annotations

import numpy as np

MU = 7.0 * np.pi
DISKS = ((-0.5, -0.5, 0.1), (0.5, 0.5, 0.2), (0.5, -0.5, 0.2))


def exact_u(x: np.ndarray, y: np.ndarray) -> np.ndarray:
    """Return sin(mu*x) sin(mu*y)."""
    return np.sin(MU * x) * np.sin(MU * y)


def forcing(x: np.ndarray, y: np.ndarray) -> np.ndarray:
    """Return the prescribed right-hand side."""
    return 2.0 * MU**2 * exact_u(x, y)


def in_domain(x: np.ndarray, y: np.ndarray) -> np.ndarray:
    """Mask points in the open square and outside every closed disk."""
    mask = (np.abs(x) < 1.0) & (np.abs(y) < 1.0)
    for cx, cy, radius in DISKS:
        mask &= (x - cx) ** 2 + (y - cy) ** 2 > radius**2
    return mask


def interior_grid(n: int = 101) -> tuple[np.ndarray, np.ndarray]:
    """Return a regular collection of points lying in Omega."""
    axis = np.linspace(-0.995, 0.995, n)
    xx, yy = np.meshgrid(axis, axis)
    mask = in_domain(xx, yy)
    return xx[mask], yy[mask]


def exposed_boundary_samples(
    n_edge: int = 240, n_circle: int = 360
) -> tuple[np.ndarray, np.ndarray]:
    """Sample the square and only exposed arcs of all circular boundaries."""
    t = np.linspace(-1.0, 1.0, n_edge, endpoint=False)
    xs = [t, np.ones_like(t), t, -np.ones_like(t)]
    ys = [-np.ones_like(t), t, np.ones_like(t), t]

    theta = np.linspace(0.0, 2.0 * np.pi, n_circle, endpoint=False)
    for index, (cx, cy, radius) in enumerate(DISKS):
        x_circle = cx + radius * np.cos(theta)
        y_circle = cy + radius * np.sin(theta)
        exposed = np.ones_like(theta, dtype=bool)
        for other_index, (ox, oy, other_radius) in enumerate(DISKS):
            if other_index != index:
                exposed &= (x_circle - ox) ** 2 + (y_circle - oy) ** 2 >= other_radius**2
        xs.append(x_circle[exposed])
        ys.append(y_circle[exposed])
    return np.concatenate(xs), np.concatenate(ys)
