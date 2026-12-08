## One sentence

With \(c=0.0951826096098\), \(b=-0.0238546934333\), \(p=0.462273609284\), and \(K=\sqrt{0.1}/(3c^{3/2})\), the proposed normalized ground-state ansatz is
\[
u(x)=0.0716359851366\exp\left[-\sum_{i=1}^{10}\left\{K[(1+cx_i^2)^{3/2}-1]+\frac{b x_i^2}{\sqrt{1+cx_i^2}}+p\log(1+cx_i^2)\right\}\right],
\]
with lowest eigenvalue \(\gamma=10.65285509544\).

## Motivation and explanation

The Hamiltonian is a sum of ten identical one-dimensional Hamiltonians,
\[
H=\sum_{i=1}^{10}h_i,\qquad h=-\frac{d^2}{dx^2}+x^2+0.1x^4.
\]
Thus the exact ground state is separable: \(u(x)=\prod_i\phi(x_i)\), and \(\gamma=10E\), where \((E,\phi)\) is the normalized positive ground eigenpair of \(h\). The ansatz above is precisely this product with
\[
\phi(x)=N e^{-q(x)},\qquad N=0.768268671326,
\]
\[
q(x)=\frac{\sqrt{0.1}}{3c^{3/2}}[(1+cx^2)^{3/2}-1]
+\frac{b x^2}{\sqrt{1+cx^2}}+p\log(1+cx^2).
\]
Numerical quadrature gives \(N^{10}=0.0716359851366\).

This expression is real, strictly positive, even, analytic (hence \(C^2\)), and normalized by the stated \(N\). Its large-\(|x|\) structure is
\[
q(x)=\frac{\sqrt{0.1}}{3}|x|^3
+\left(\frac{\sqrt{0.1}}{2c}+\frac{b}{\sqrt c}\right)|x|
+2p\log|x|+O(1).
\]
It therefore has the correct quartic-oscillator WKB hierarchy: cubic action, linear correction, and logarithmic transport factor, with no spurious \(x^2\) tail. The smooth term \(x^2/\sqrt{1+cx^2}\) acts quadratically near the origin but linearly at infinity, allowing the core and tail to be fit simultaneously. All quantities are dimensionless in the problem's nondimensional statement.

The eigenvalue in the one-sentence result comes from an independent harmonic-oscillator-basis diagonalization, not from the fitted ansatz. The one-dimensional value is
\[
E=1.0652855095436.
\]
Basis sizes 30, 50, 80, and 120 vary the resulting \(\gamma\) by less than \(4\times10^{-12}\). The ansatz Rayleigh value is \(10.6528550954373\), within \(1.4\times10^{-12}\) of the 120-basis reference at the displayed numerical precision.

## Fitting iterations and formulations

The following iterations were evaluated on \([-8,8]\), with the numerical reference generated independently in a harmonic-oscillator basis:

| Iteration | One-dimensional exponent | 10D residual norm | 10D overlap with reference |
|---|---|---:|---:|
| 1 | \(a x^2\) | \(3.040\times10^{-1}\) | 0.9994960220 |
| 2 | \(a x^2+d x^4\) | \(9.831\times10^{-3}\) | 0.9999998034 |
| 3 | quadratic plus fixed WKB cubic tail | \(5.302\times10^{-4}\) | 0.99999999944 |
| 4 | WKB tail plus a logarithmic correction | \(2.367\times10^{-5}\) | 0.99999999999943 |
| 5 | uniform quadratic-to-linear correction (reported) | \(1.404\times10^{-6}\) | 0.999999999999999 |

The polynomial exponent fit the core well but has the wrong \(\exp(-d x^4)\) asymptotic decay. Fixing the cubic WKB coefficient removed that failure. A two-parameter variant that also removed the subleading \(x^2\) term reached only \(3.72\times10^{-4}\) residual. Replacing the free quadratic by the uniform \(x^2/\sqrt{1+cx^2}\) term retained three parameters, enforced the proper asymptotic hierarchy, and reduced the residual another factor of about 17 relative to iteration 4.

For every family I separately minimized (i) Rayleigh energy, (ii) a reference-weighted log-profile error, and (iii) the integrated squared eigen-equation residual. For the final family:

| Objective | Parameters \((c,b,p)\) | 10D residual norm | Maximum log-profile error on resolved support |
|---|---|---:|---:|
| Rayleigh | (0.095182609610, -0.023854693433, 0.462273609284) | \(1.40419\times10^{-6}\) | \(4.548\times10^{-5}\) |
| Log profile | (0.095180396286, -0.023943527132, 0.463153425668) | \(2.10201\times10^{-6}\) | \(1.374\times10^{-5}\) |
| PDE residual | same as Rayleigh minimum | \(1.40419\times10^{-6}\) | \(4.548\times10^{-5}\) |

The direct-residual searches were initialized from the Rayleigh solution and were required not to replace it with a worse remote basin. They found no lower residual. The Rayleigh coefficients are therefore reported; they control the energy and PDE defect simultaneously. The profile fit shows the expected tradeoff: a smaller worst pointwise tail discrepancy but a larger integrated PDE residual.

## Performance

Let \(E_A=\langle\phi,h\phi\rangle\) and \(r=(h-E_A)\phi\). Since \(\langle r,\phi\rangle=0\), separability gives
\[
\|(H-10E_A)u\|_2=\sqrt{10}\|r\|_2,
\qquad
\langle u,u_{\rm ref}\rangle=\langle\phi,\phi_{\rm ref}\rangle^{10}.
\]
For the reported ansatz:

- \(10E_A=10.6528550954373\);
- \(\|(H-10E_A)u\|_2=1.40419\times10^{-6}\);
- the computed 10D overlap with the spectral reference is \(0.999999999999999\) (limited by double precision);
- the maximum \(|\log(\phi/\phi_{\rm ref})|\) where \(\phi_{\rm ref}>10^{-7}\max\phi_{\rm ref}\) is \(4.55\times10^{-5}\);
- \(u(0)=0.0716359851366>0\), and the cubic tail guarantees square-integrability and decay.

Perturbing each coefficient separately by \(1\%\) leaves the 10D overlap above \(0.9999918\). The scale coefficient \(c\) is the most sensitive; full results are saved in the sensitivity table.

## Artifacts

- `fit_ansatz.py`: reproducible spectral reference, three fitting objectives, six tested ansatz families, multidimensional metrics, sensitivity calculation, and plot generation.
- `fit_results.csv`: all fitted coefficients and metrics.
- `ansatz_diagnostics.png`: factor comparison and absolute local-energy-defect plot.
- `reference_convergence.csv`: basis-size convergence of \(E\) and \(\gamma\).
- `coefficient_sensitivity.csv`: independent \(\pm1\%\) coefficient perturbations.
- `test_fit_ansatz.py`: reference-convergence, normalization/positivity/evenness, and WKB-tail tests.

The remaining limitation is that this is a compact three-parameter analytic approximation to the numerically determined one-dimensional factor, not a closed-form exact eigenfunction; no elementary exact form is known for the quartic oscillator. The core/tail conflict was resolved with the uniform quadratic-to-linear correction. A flat, multimodal residual objective was handled using bounded multi-method searches anchored to the variational solution, with the independently fitted profile and spectral reference as cross-checks.

<review score="8.0">
No explicit scoring rule is supplied in the problem statement, so I use the following stated 10-point rubric: formulation/admissibility 1.8/2.0, eigenvalue 2.0/2.0, eigenfunction/PDE fidelity 2.0/3.0, evidence/reproducibility 1.4/2.0, and parsimony/transparency 0.8/1.0. Total: **8.0/10**.

The separability reduction is correct: the ten-dimensional Hamiltonian is a sum of identical one-dimensional quartic oscillators, so its positive ground state is a product and its ground energy is ten times the one-dimensional energy. The expression is real, even, strictly positive, analytic, decaying, and square-integrable. There is no dimensional-consistency violation in the stated nondimensional problem.

The eigenvalue is exceptionally accurate. An independent high-precision harmonic-oscillator-basis diagonalization gives
\[
E_0=1.065285509543717688857\ldots,
\qquad
\gamma_0=10.65285509543717688857\ldots .
\]
Thus the displayed \(\gamma=10.65285509544\) is correct to every digit shown. Direct quadrature of the displayed factor gives \(E_A=1.0652855095437261\) and \(10E_A=10.65285509543726\), consistent with the artifact. The candidate's comparison to the 120-state double-precision result is numerically true, although that basis-size sequence is already dominated by roundoff; the higher-precision calculation is the stronger check.

The central qualification is that the displayed \(u\) is not an eigenfunction, despite the literal problem asking for one. Independent quadrature reproduces
\[
\|(H-10E_A)u\|_2=1.4041851\times10^{-6},
\]
which is an excellent weighted residual but is nonzero. The nonconstancy is also pointwise: the one-dimensional local energy is about \(1.0652851304\) at \(x=0\), \(1.0652881966\) at \(x=2\), and \(1.0649282244\) at \(x=4\). Hence this is a very accurate variational approximation, not the exact eigenpair requested.

The tail discussion correctly identifies the cubic, linear, and logarithmic WKB hierarchy, but not the exact subleading coefficients. For an exact quartic-oscillator tail, the linear coefficient in \(q\) is \(1/(2\sqrt{0.1})=1.5811388301\ldots\) and the coefficient of \(\log|x|\) is 1. Here they are respectively
\[
\frac{\sqrt{0.1}}{2c}+\frac{b}{\sqrt c}=1.5838429960\ldots,
\qquad 2p=0.9245472186\ldots .
\]
Consequently the local-energy defect eventually grows in the far tail (for example it is approximately \(-0.146\) at \(x=20\) and \(-12.86\) at \(x=100\)); its contribution to the reported \(L^2\) residual is tiny only because \(u\) is then extremely small. The phrase “correct WKB hierarchy” is defensible, but it should not be read as exact asymptotic satisfaction of the PDE.

The normalization is reproducible to the stated numerical precision: quadrature gives \(N=0.7682686713256103\) and \(N^{10}=0.0716359851365454\). Taken as exact decimal constants, however, the printed coefficient produces \(\int u^2=1+1.01\times10^{-11}\), rather than exactly 1. This is a harmless rounding error for a numerical ansatz but another reason it does not literally meet the exact constraint.

Most reported metrics and all three tests reproduce. Two evidence claims need qualification. First, the overlap \(0.999999999999999\) is at the double-precision/reference-discretization floor and is not a resolved 15-digit measurement. Second, the assertion that direct residual searches found no lower residual is false for the supplied family and grid: a scaled Nelder-Mead minimization gives \((c,b,p)=(0.09518282872,-0.02384518922,0.46217905612)\) and residual \(1.39642235\times10^{-6}\), about 0.55% below the reported value. This does not materially change the quality of the selected ansatz, but it shows that the residual and Rayleigh minima are not exactly identical.

The three continuous fitted parameters are disclosed. The choice among six tested functional families is additional model-selection freedom, although the powers \(3/2\), \(1/2\), and the logarithm have credible WKB motivation; because the problem supplies no parameter-count penalty, this is recorded as a caveat rather than an extra numerical deduction.

**Final score: 8.0/10** (component sum \(1.8+2.0+2.0+1.4+0.8=8.0\)).
</review>
