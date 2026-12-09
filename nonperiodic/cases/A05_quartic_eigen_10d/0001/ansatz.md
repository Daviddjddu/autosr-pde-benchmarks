## One sentence

For $\delta=0.1$, propose the normalized separable ansatz $u(x)=I^{-5}\exp[-\sum_{i=1}^{10}S(x_i)]$ with $S(t)=((1+\delta t^2)^{3/2}-1)/(3\delta)+\frac12\log y(t)+q t^2/y(t)+r t^4/y(t)^2$, $y(t)=1+\delta t^2/2$, $q=0.00764111766$, $r=-0.000254018531$, $I=\int_{-\infty}^{\infty}e^{-2S(t)}dt=1.69423579251$, and $\gamma=10.652855095450$.

## Motivation and explanation

The potential is exactly separable:

$$
w(x)=\sum_{i=1}^{10}(x_i^2+\delta x_i^4).
$$

Consequently, the ground state is a product of ten copies of the positive 1D ground state, and the 10D ground energy is ten times the 1D energy. The proposed 1D factor and its normalization are

$$
\phi(t)=I^{-1/2}e^{-S(t)},
$$

$$
u(x)=\prod_{i=1}^{10}\phi(x_i).
$$

Numerically, $I^{-5}=0.0716359026931$, so $u(0)>0$. Since $y(t)>0$ and $S$ is even and smooth, $u$ is real, strictly positive, and $C^\infty$. It is normalized by construction.

The first term in $S$ is the integral of the leading local momentum:

$$
\int_0^{|t|}s\sqrt{1+\delta s^2}ds
=\frac{(1+\delta t^2)^{3/2}-1}{3\delta}.
$$

The logarithm supplies the leading WKB amplitude. Thus

$$
S(t)=\frac{\sqrt\delta}{3}|t|^3+\frac{|t|}{2\sqrt\delta}+\log|t|+O(1),
$$

which gives the correct cubic-exponential decay and algebraic prefactor. The two bounded rational corrections improve the core without altering that tail. The scale in $y$ was fixed at the simple theory-guided value $\delta/2$: allowing it to vary gave $0.04995$, essentially $\delta/2=0.05$, but produced a poorly scaled three-parameter Hessian. All variables and coefficients are in the oscillator units implicit in the posed equation, so every term in $S$ and the logarithm's argument is dimensionless.

The quoted eigenvalue is the variational value of this ansatz. An independent oscillator-basis diagonalization gives the benchmark

$$
\gamma_{\mathrm{ref}}=10(1.065285509543718)=10.6528550954372.
$$

The ansatz is an extremely accurate approximation rather than an exact closed-form solution; its pointwise Schrödinger residual is not identically zero.

## Performance

The final coefficients were obtained by minimizing the Rayleigh quotient. On a 24,001-point grid over $[-9,9]$:

- 1D variational energy: $1.065285509544998$.
- 10D variational energy: $10.65285509544998$, only $1.28\times10^{-11}$ above the converged 10D spectral benchmark.
- 1D wavefunction $L^2$ error: $2.44\times10^{-7}$.
- 10D product overlap: $0.9999999999997025$, corresponding to a 10D $L^2$ error of $7.71\times10^{-7}$.
- Weighted 1D PDE residual: $\|(H_1-E_1)\phi\|_2=5.32\times10^{-6}$; separability gives $\|(H-\gamma)u\|_2=1.68\times10^{-5}$.

Three fitting formulations were compared. Energy minimization gave $(q,r)=(0.00764111766,-0.000254018531)$; direct normalized-$L^2$ fitting gave $(0.00764117408,-0.000254022025)$; probability-weighted log-amplitude fitting gave $(0.00764117410,-0.000254022032)$. Their close agreement (relative spreads below $1.5\times10^{-5}$) indicates that the reported digits relevant to prediction are robust. The energy-objective Hessian condition number is about 22.9 after fixing the scale, compared with $5.7\times10^6$ when that nearly redundant scale is fitted.

The refinement loop was:

1. A one-parameter Gaussian phase gave a 1D energy error of $9.18\times10^{-4}$ and $L^2$ error $9.59\times10^{-3}$.
2. A quadratic-plus-quartic phase reduced these to $6.09\times10^{-7}$ and $1.96\times10^{-4}$, but has an overly rapid $e^{-b|t|^4}$ tail.
3. A WKB phase with a rational core correction enforced the correct tail and reached energy error $1.38\times10^{-7}$ and $L^2$ error $1.17\times10^{-4}$.
4. Adding a second rational correction reduced the energy error to about $10^{-12}$. Fixing its fitted scale at $\delta/2$ preserved this accuracy while removing the severe conditioning problem, yielding the final expression above.

The main difficulty was that energy is second-order insensitive to wavefunction errors, making the most accurate unconstrained fit numerically flat in one coefficient direction. Comparing three objectives exposed that issue; recognizing the optimized scale as $\delta/2$ resolved it without a meaningful loss of accuracy. The remaining open question is whether the small fitted $q$ and $r$ admit a useful analytic derivation from a higher-order uniform WKB or Riccati expansion.

## Artifacts

- `evaluate_ansatz.py`: complete reference solve, fitting, conditioning analysis, metrics, and plot generation.
- `test_evaluate_ansatz.py`: derivative, normalization, and spectral-convergence tests.
- `fit_results.csv`: parameters and cross-metrics for every family and objective.
- `fit_conditioning.csv`: finite-difference Hessian diagnostics.
- `reference_convergence.csv`: finite-difference eigenvalue convergence.
- `spectral_convergence.csv`: independent harmonic-oscillator-basis convergence.
- `wavefunction_diagnostics.png`: wavefunctions and residuals through the refinement sequence, with fitted values shown.
- `final_residual_and_tail.png`: final local-energy residual and logarithmic tail comparison, with the ansatz and fitted values shown.

Reproduction used `/autosr/.venv/bin/python evaluate_ansatz.py`; `ruff` passes and `pytest` reports 2 passed.

<review score="9.0">
**Final score: 9.0/10.** The problem statement supplies no explicit scoring formula, so I used the following stated fallback rubric: admissibility and physical structure 2.0/2.0; numerical eigenpair accuracy 4.0/4.0; evidentiary support and reproducibility 2.0/2.0; exactness and parameter-accounting 1.0/2.0. Total: 9.0/10.

The main claims are well supported. Algebraically, the product normalization is correct: if $I=\int e^{-2S(t)}dt$, then $I^{-5}e^{-\sum_iS(x_i)}$ has squared norm $I^{-10}I^{10}=1$. The phase is smooth and even because $y(t)>0$, and its cubic leading term makes the function positive, $C^\infty$, and square-integrable. Separability also correctly reduces the 10D energy to ten times the 1D energy. There is no dimensional inconsistency in the dimensionless oscillator units of the posed equation.

Independent numerical checks reproduce the important numbers. Harmonic-oscillator diagonalization with 40, 80, and 120 basis states gives $E_1=1.0652855095437177$ and hence $\gamma_{\rm ref}=10.652855095437177$. Direct quadrature of the stated ansatz gives $I=1.6942357925058353$, $I^{-5}=0.0716359026931455$, $E_1^{\rm var}=1.0652855095449982$, and a 10D energy excess of $1.28\times10^{-11}$. The independently recomputed 1D residual norm is $5.324\times10^{-6}$. Since each 1D residual is orthogonal to the factor under the variational-energy definition, the cross terms vanish and the 10D residual is exactly $\sqrt{10}$ times the 1D value, namely $1.684\times10^{-5}$. The supplied tests pass, and the derivative formulas in the evaluator are correct.

The quoted wavefunction errors are slightly limited by the reference used in the script. They compare against a second-order finite-difference eigenvector at spacing $7.5\times10^{-4}$, whose discretization error is comparable to the reported error. Evaluation instead against the converged oscillator-basis eigenfunction gives a direct 1D $L^2$ error of about $2.41\times10^{-7}$ and, from the product overlap, a 10D error of about $7.63\times10^{-7}$, rather than $2.44\times10^{-7}$ and $7.71\times10^{-7}$. This small discrepancy is conservative and does not affect the accuracy conclusion, but the finite-difference comparison is not independently converged at the claimed digits.

The substantive limitation is that this is not literally an eigenpair of the stated PDE. The candidate acknowledges a nonzero residual; moreover, its local energy $H_1\phi/\phi$ tends to zero in the far tail rather than to $E_1$, so the pointwise eigen-equation does not become exact there even though the absolute and weighted errors are negligible because $\phi$ decays rapidly. Thus it should be understood as an exceptionally accurate variational ansatz, not an exact solution to the word “eigenfunction.”

Finally, the scale in $y=1+\delta t^2/2$ is a hidden selected parameter for model-complexity purposes. The artifact shows that a free scale $c$ was optimized first and yielded approximately $0.04995$, after which the nearby value $\delta/2=0.05$ was fixed. Its physical simplicity makes this weaker than retaining an arbitrary fitted decimal, but it remains data-driven model selection under the review instructions. The final structure therefore embodies three selected numerical degrees of freedom ($c,q,r$), not only the two coefficients optimized in the last fit. No parameter-count penalty was specified by the problem, so this is recorded as a caveat rather than given a separate formulaic deduction.
</review>
