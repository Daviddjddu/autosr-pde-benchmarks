"""Iteration 1: symbolic derivation in the terminal-compatible radial family."""

from pathlib import Path

import sympy as sp

OUT = Path(__file__).resolve().parent


def main() -> None:
    d, lam, theta, m, s = sp.symbols(
        "d lambda theta m s", positive=True, real=True
    )
    c = sp.symbols("c", real=True)
    # q(x) = ||x||^2/d.  Its generator contributions are constants.
    diffusion_q = theta**2
    jump_q = lam * (m**2 + s**2)
    forcing = lam * (m**2 + s**2) + theta**2

    # First terminal-compatible proposal: u = q + c(1-t).
    residual = -c + diffusion_q + jump_q - forcing
    residual = sp.simplify(residual)
    fitted_c = sp.solve(sp.Eq(residual, 0), c)

    numeric = {
        d: 100,
        lam: sp.Rational(3, 10),
        theta: sp.Rational(3, 10),
        m: 1,
        s: sp.Rational(1, 100),
    }
    lines = [
        "Iteration 1: terminal-compatible radial ansatz u=q+c(1-t)",
        f"diffusion(q) = {diffusion_q}",
        f"jump(q) = {jump_q}",
        f"F = {forcing}",
        f"residual = {residual}",
        f"residual equation solution = {fitted_c}",
        f"numeric F = {sp.N(forcing.subs(numeric), 12)}",
        "conclusion: c=0, hence u=q is already an exact solution.",
    ]
    (OUT / "iteration1_symbolic.txt").write_text("\n".join(lines) + "\n")
    print("\n".join(lines))


if __name__ == "__main__":
    main()
