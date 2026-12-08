## One sentence

The second periodic eigenpair is

\[
\psi_2(x)=S_1(x_1;3/4)\prod_{i=2}^{10}C_0(x_i;1/10),\qquad
\lambda_2=b_1(3/4)+9a_0(1/10)=0.1410654271986565,
\]

where \(C_0\) and \(S_1\) are respectively the normalized even ground and odd first-excited periodic Mathieu functions.

## Motivation and explanation

Write the Hamiltonian as a tensor sum \(H=\sum_{i=1}^{10}h_{a_i}\), with

\[
h_a=-\frac{d^2}{dx^2}+a\cos(2x).
\]

Thus every product of one-dimensional eigenfunctions is an eigenfunction, and its eigenvalue is the sum of its one-dimensional eigenvalues.  In the standard Mathieu convention,

\[
-f''+2q\cos(2x)f=\mu f,
\]

the required parameters are \(q=a/2\).  Define \(C_0(x;q)\) to be the \(2\pi\)-periodic even solution with eigenvalue \(a_0(q)\), and \(S_1(x;q)\) the \(2\pi\)-periodic odd solution with eigenvalue \(b_1(q)\).  Both are scaled here so that \(\int_0^{2\pi}C_0^2dx=\int_0^{2\pi}S_1^2dx=2\pi\).  This definition makes the displayed product satisfy the requested ten-dimensional normalization exactly.

The one-dimensional energies from the converged Fourier calculation are

\[
a_0(0.75)=-0.2658780338622578,\quad b_1(0.75)=0.1860163214034440,
\]

\[
a_0(0.10)=-0.0049945438005314,\quad b_1(0.10)=0.8987655569943466.
\]

Consequently, exciting coordinate 1 costs \(0.4518943552657018\), whereas exciting any of coordinates 2 through 10 costs \(0.9037601007948780\).  Since all product excitation costs add, the former is the unique lowest excitation.  This proves that the stated product is the second eigenfunction when eigenvalues are counted with multiplicity; it is not one of a degenerate family.

For a concrete Fourier realization, the two factors begin as

\[
S_1(x;0.75)=1.409090460235\sin x-0.120211721495\sin(3x)+0.003635074741\sin(5x)-0.000055858889\sin(7x)+\cdots,
\]

\[
C_0(x;0.10)=0.999376921783-0.049914318091\cos(2x)+0.000311872548\cos(4x)-0.000000866196\cos(6x)+\cdots.
\]

There are no fitted free parameters: the coefficients and characteristic values are fixed by the supplied potential.  The coordinates are angles and hence dimensionless; \(q=a/2\) is dimensionless, while \(a_0\), \(b_1\), and \(\lambda\) have the same energy units as the kinetic operator and potential.

## Performance

I used three successive forms, all evaluated with the same normalized Fourier representation:

| Iteration | Product form | Rayleigh energy | Normalized residual |
|---|---|---:|---:|
| 1 | Bare \(\sin x_1\) times constants | 0.250000000000 | \(8.62\times10^{-1}\) |
| 2 | First-order dressed Mathieu factors | 0.141890642505 | \(1.04\times10^{-1}\) |
| 3 | Mathieu product, Fourier cutoff \(|n|\le30\) | 0.141065427199 | \(7.64\times10^{-15}\) |

The third calculation is a direct diagonalization of the Hermitian Fourier matrix \(H_{nn}=n^2\), \(H_{n,n\pm2}=a/2\), rather than a nonlinear fit.  It agrees with the independent special-function evaluation \(b_1(0.75)+9a_0(0.10)\) within \(8.33\times10^{-17}\).  The spectral value is stable to the shown digits from cutoff 10 onward; the full cutoff history is in `convergence.csv`.

## Artifacts

- `analyze_doublewell.py` implements the three iterations, the Fourier eigensolver, residual calculation, special-function cross-check, coefficient export, and plots.  Run it with `timeout 600 /autosr/.venv/bin/python analyze_doublewell.py`.
- `test_analyze_doublewell.py` contains two regression tests: normalization/residual/value and the coordinate-gap ordering.  `pytest -q` reports `2 passed`; `ruff check` passes for both Python files.
- `diagnostics.json` records all numerical energies, residuals, gaps, and the Mathieu cross-check.
- `fourier_coefficients.csv` gives the retained real Fourier coefficients; `convergence.csv` gives cutoff convergence.
- `one_dimensional_factors.png` visualizes the two factors and their potentials; `convergence.png` visualizes spectral convergence.

The only numerical issue was that a direct bare sinusoid ignores strong Mathieu dressing, producing a large residual.  Adding the perturbative harmonics reduced it by almost an order of magnitude, and using the compact exact Mathieu expression resolved it to floating-point precision.  No open modeling question remains for the stated periodic problem.

<review score="10">
Final score: **10/10**.

The problem statement supplies no separate point allocation, so the total below uses the standard 10-point review scale: mathematical correctness 6/6, numerical verification 3/3, and specification/reproducibility 1/1; total \(6+3+1=10\).

The separability argument is correct.  For \(H=\sum_i h_{a_i}\), the displayed tensor product is an exact eigenfunction and its eigenvalue is the stated sum of one-dimensional characteristic values.  Independent evaluation with `scipy.special` gives ground energy 
\(-0.3108289280670408\), the proposed state \(0.1410654271986564\), and the least competing weak-coordinate excitation \(0.5929311727278532\).  Thus the strong-coordinate odd excitation has gap \(0.4518943552656972\), below the weak-coordinate gap \(0.9037601007948941\), establishing that it is the second eigenvalue counting multiplicity.  No lower or degenerate competing first excitation is indicated.

I reran the supplied spectral script.  Its Fourier value agrees with the special-function value to the reported precision, and the cutoff history is converged to the displayed digits by cutoff 10.  I also reran the regression suite (`2 passed`) and static check (all checks passed).  The residual quoted as \(7.64\times10^{-15}\) is the norm of the residual for a product of individually unit Fourier vectors; under the stated Fourier convention this is exactly the residual normalized by the requested ten-dimensional \(L^2\) norm.  Although `diagnostics.json` calls it “relative,” it is not divided by the eigenvalue; this is only terminology and does not affect the valid normalized residual claim.

The per-coordinate normalization \(\int_0^{2\pi} f^2=2\pi\) makes the product normalization \((2\pi)^{10}\) exactly.  The expression is dimensionally consistent because the coordinates and Mathieu parameter are dimensionless angles/coefficients, while all characteristic values have energy units.  The coefficients are consequences of the specified operator rather than fitted or cross-candidate-selected parameters, so there is no parameter-count or data-leakage concern.
</review>
