"""Create an exact SymPy certificate for the proposed eigenpair."""

from pathlib import Path

import sympy as sp


def main() -> None:
    x = sp.symbols("x", real=True)
    phi = sp.sqrt(2) * sp.sin(sp.pi * x)
    one_d_norm = sp.integrate(phi**2, (x, 0, 1))
    one_d_equation = sp.simplify(-sp.diff(phi, x, 2) - sp.pi**2 * phi)
    amplitude_10d = sp.simplify(sp.sqrt(2) ** 10)
    norm_10d = sp.simplify(one_d_norm**10)
    eigenvalue_10d = 10 * sp.pi**2

    assert one_d_norm == 1
    assert one_d_equation == 0
    assert amplitude_10d == 32
    assert norm_10d == 1

    certificate = (
        f"1D normalized factor: {phi}\n"
        f"1D norm squared: {one_d_norm}\n"
        f"1D equation residual: {one_d_equation}\n"
        f"10D product amplitude: {amplitude_10d}\n"
        f"10D norm squared: {norm_10d}\n"
        f"10D eigenvalue: {eigenvalue_10d}\n"
        "Interior sign: positive because sin(pi*x)>0 for 0<x<1.\n"
        "Boundary trace: zero because a sine factor vanishes when any x_i is 0 or 1.\n"
    )
    output = Path(__file__).resolve().parent / "symbolic_certificate.txt"
    output.write_text(certificate, encoding="utf-8")
    print(certificate, end="")


if __name__ == "__main__":
    main()
