"""Derive the small-amplitude cosine and eigenvalue series symbolically."""

import sympy as sp


def main() -> None:
    amplitude = sp.symbols("a")
    max_order = 8
    eigen_symbols = sp.symbols("l2 l4 l6 l8")
    eigenvalue = sum(
        symbol * amplitude**power
        for symbol, power in zip(eigen_symbols, range(2, max_order + 1, 2), strict=True)
    )
    coefficients = [sp.Integer(1)]
    unknowns = list(eigen_symbols)
    for mode in range(1, max_order + 1):
        powers = range(mode, max_order + 1, 2)
        symbols = sp.symbols(" ".join(f"c{mode}_{power}" for power in powers))
        if not isinstance(symbols, tuple):
            symbols = (symbols,)
        unknowns.extend(symbols)
        coefficients.append(
            sum(symbol * amplitude**power for symbol, power in zip(symbols, powers, strict=True))
        )
    coefficients.append(sp.Integer(0))

    recurrences = [eigenvalue - amplitude * coefficients[1] / 2]
    recurrences.append(
        (1 - eigenvalue) * coefficients[1]
        + amplitude
        + amplitude * coefficients[2] / 2
    )
    for mode in range(2, max_order + 1):
        recurrences.append(
            (mode**2 - eigenvalue) * coefficients[mode]
            + amplitude * (coefficients[mode - 1] + coefficients[mode + 1]) / 2
        )

    equations = []
    for recurrence in recurrences:
        expanded = sp.series(recurrence, amplitude, 0, max_order + 1).removeO().expand()
        for power in range(max_order + 1):
            coefficient = expanded.coeff(amplitude, power)
            if coefficient != 0:
                equations.append(coefficient)
    solution = sp.solve(equations, unknowns, dict=True)[0]
    lines = [f"lambda = {sp.expand(eigenvalue.subs(solution))}"]
    lines.extend(
        f"c_{mode} = {sp.expand(coefficients[mode].subs(solution))}"
        for mode in range(1, 6)
    )
    with open("perturbation_series.txt", "w", encoding="utf-8") as handle:
        handle.write("\n".join(lines) + "\n")


if __name__ == "__main__":
    main()
