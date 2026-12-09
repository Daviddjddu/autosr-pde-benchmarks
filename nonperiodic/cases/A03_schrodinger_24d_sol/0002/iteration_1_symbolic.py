"""Iteration 1: derive coefficient conditions for an exponential ansatz."""

from pathlib import Path

import sympy as sp

OUT = Path(__file__).resolve().parent


def main() -> None:
    a, beta, c, q = sp.symbols("A beta C Q", real=True)
    # For u=A exp(beta C), Delta(u)/u=beta Delta(C)+beta^2 |grad C|^2
    # and the problem definitions give Delta(C)=-C and |grad C|^2=Q.
    reduced = sp.expand(
        beta * c
        - beta**2 * q
        + a**2 * sp.exp(2 * beta * c)
        - sp.Rational(1, 9) * sp.exp(2 * c)
        + q
        - c
    )
    exact = sp.simplify(reduced.subs({beta: 1, a**2: sp.Rational(1, 9)}))

    report = (
        "Iteration 1: symbolic exponential family\n"
        "========================================\n"
        f"R/u = {sp.sstr(reduced)}\n"
        "Coefficient matching for an identity in C and Q gives beta=1 and A^2=1/9.\n"
        f"Substitution check: {sp.sstr(exact)}\n"
        "Candidates before imposing the mean: u=+(1/3) exp(C), u=-(1/3) exp(C).\n"
    )
    (OUT / "iteration_1_symbolic.txt").write_text(report, encoding="utf-8")
    print(report)


if __name__ == "__main__":
    main()
