"""Iteration 3: closed form, symbolic check, and independent BVP validation."""

from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import sympy as sp
from scipy.integrate import solve_bvp
from scipy.special import expi

HERE = Path(__file__).resolve().parent
A = 0.25
R = 1.0
D = 6
T = 2.0


def antiderivative(r: np.ndarray | float) -> np.ndarray | float:
    r_array = np.asarray(r)
    value = (
        25.0 * expi(5.0 * r_array**2)
        - np.exp(5.0 * r_array**2) * (5.0 / r_array**2 + 1.0 / r_array**4)
    ) / 4.0
    return float(value) if value.ndim == 0 else value


F_A = antiderivative(A)
F_R = antiderivative(R)
DENOMINATOR = F_R - F_A


def q_closed(r: np.ndarray | float) -> np.ndarray | float:
    return (F_R - antiderivative(r)) / DENOMINATOR


def bvp_rhs(r: np.ndarray, y: np.ndarray) -> np.ndarray:
    # q'' + (5/r - 10r)q' = 0.
    return np.vstack((y[1], (10.0 * r - 5.0 / r) * y[1]))


def bvp_boundary(ya: np.ndarray, yb: np.ndarray) -> np.ndarray:
    return np.array([ya[0] - 1.0, yb[0]])


def symbolic_residual() -> sp.Expr:
    r = sp.symbols("r", positive=True)
    f = (
        25 * sp.Ei(5 * r**2)
        - sp.exp(5 * r**2) * (5 / r**2 + 1 / r**4)
    ) / 4
    q = (f.subs(r, 1) - f) / (f.subs(r, 1) - f.subs(r, sp.Rational(1, 4)))
    return sp.simplify(2 * (sp.diff(q, r, 2) + 5 * sp.diff(q, r) / r) - 20 * r * sp.diff(q, r))


def finite_difference_max_residual(n_points: int) -> tuple[float, float]:
    """Return grid spacing and max residual away from boundary stencils."""
    r = np.linspace(A, R, n_points)
    q = np.asarray(q_closed(r))
    h = r[1] - r[0]
    q_prime = np.gradient(q, h, edge_order=2)
    q_second = np.gradient(q_prime, h, edge_order=2)
    residual = T * (q_second + (D - 1) * q_prime / r) - 20.0 * r * q_prime
    return h, float(np.max(np.abs(residual[4:-4])))


def main() -> None:
    r = np.linspace(A, R, 2001)
    q = np.asarray(q_closed(r))

    initial = np.vstack(((R - r) / (R - A), -np.ones_like(r) / (R - A)))
    solution = solve_bvp(bvp_rhs, bvp_boundary, r, initial, tol=1e-11, max_nodes=20000)
    if not solution.success:
        raise RuntimeError(solution.message)
    q_bvp = solution.sol(r)[0]
    discrepancy = q - q_bvp

    h = r[1] - r[0]
    q_prime_fd = np.gradient(q, h, edge_order=2)
    q_second_fd = np.gradient(q_prime_fd, h, edge_order=2)
    residual_fd = T * (q_second_fd + (D - 1) * q_prime_fd / r) - 20.0 * r * q_prime_fd
    interior = slice(4, -4)

    expression_residual = symbolic_residual()
    if expression_residual != 0:
        raise AssertionError(f"Symbolic residual did not vanish: {expression_residual}")

    table = pd.DataFrame(
        {
            "r": r,
            "q_closed": q,
            "q_bvp": q_bvp,
            "closed_minus_bvp": discrepancy,
            "finite_difference_residual": residual_fd,
        }
    )
    table.to_csv(HERE / "iteration3_diagnostics.csv", index=False)

    convergence = pd.DataFrame(
        [
            (n_points, *finite_difference_max_residual(n_points))
            for n_points in (251, 501, 1001, 2001, 4001)
        ],
        columns=["n_points", "h", "max_interior_abs_residual"],
    )
    convergence.to_csv(HERE / "iteration3_fd_convergence.csv", index=False)
    observed_orders = np.log2(
        convergence["max_interior_abs_residual"].to_numpy()[:-1]
        / convergence["max_interior_abs_residual"].to_numpy()[1:]
    )

    fig, axes = plt.subplots(1, 2, figsize=(11, 4.3))
    axes[0].plot(r, q, label="closed form", linewidth=2)
    axes[0].plot(r, q_bvp, "--", label="solve_bvp reference")
    axes[0].set(xlabel="r", ylabel="q", title="Iteration 3: final solution")
    axes[0].legend()
    axes[0].grid(alpha=0.25)
    axes[1].semilogy(r, np.maximum(np.abs(discrepancy), 1e-18))
    axes[1].set(xlabel="r", ylabel="|closed form - BVP|", title="Independent agreement")
    axes[1].grid(alpha=0.25)
    fig.suptitle(
        "q(r)=[F(1)-F(r)]/[F(1)-F(1/4)]; no fitted parameters",
        fontsize=10,
    )
    fig.tight_layout()
    fig.savefig(HERE / "iteration3_closed_form_validation.png", dpi=180)
    plt.close(fig)

    summary = (
        "Iteration 3: explicit closed form\n"
        f"F(A)={F_A:.17g}\n"
        f"F(R)={F_R:.17g}\n"
        f"denominator={DENOMINATOR:.17g}\n"
        f"q(A)={q[0]:.17g}\n"
        f"q(R)={q[-1]:.17g}\n"
        f"q range=[{q.min():.17g}, {q.max():.17g}]\n"
        f"largest forward difference={np.max(np.diff(q)):.17g}\n"
        f"symbolic Lq={expression_residual}\n"
        f"max |closed form - solve_bvp|={np.max(np.abs(discrepancy)):.17g}\n"
        f"max interior finite-difference |Lq|={np.max(np.abs(residual_fd[interior])):.17g}\n"
        f"finite-difference observed orders={np.array2string(observed_orders, precision=4)}\n"
        f"BVP mesh nodes={solution.x.size}\n"
        "Conclusion: retain the closed form, with the integral ratio as the most "
        "transparent and numerically robust primary representation.\n"
    )
    (HERE / "iteration3_summary.txt").write_text(summary, encoding="utf-8")
    (HERE / "iteration3_symbolic_check.txt").write_text(
        f"SymPy simplified PDE residual: {expression_residual}\n", encoding="utf-8"
    )
    print(summary, end="")


if __name__ == "__main__":
    main()
