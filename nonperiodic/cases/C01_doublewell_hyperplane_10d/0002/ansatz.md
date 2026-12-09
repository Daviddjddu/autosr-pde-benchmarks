## One sentence

The bounded committor is the parameter-free one-dimensional quadrature
\[
q(x)=Q(x_1)=\frac{\displaystyle\int_{-1}^{x_1}\exp\{5[(s^2-1)^2-1]\}ds}{\displaystyle\int_{-1}^{1}\exp\{5[(s^2-1)^2-1]\}ds},
\]
where the harmless exponent shift by \(-5\) improves numerical stability and cancels between numerator and denominator.

## Motivation and explanation

Write \(W(x_1)=(x_1^2-1)^2\). The potential is separable, the two boundary values depend only on \(x_1\), and there are no transverse boundaries. The ansatz \(q(x)=Q(x_1)\) therefore gives
\[
TQ''-W'Q'=0, \qquad Q(-1)=0, \qquad Q(1)=1.
\]
Equivalently,
\[
\frac{d}{dx_1}\{e^{-W/T}Q'\}=0,
\]
so \(Q'\) is proportional to \(e^{W/T}\). Integrating and imposing the two endpoint values yields the stated formula. Since \(T=0.2\), \(W/T=5W\); subtracting the constant \(5\) from the exponent changes neither the normalized quotient nor the PDE.

This construction directly gives all requested constraints:

- The integrand and denominator are positive, hence \(Q'>0\), \(Q(-1)=0\), \(Q(1)=1\), and \(0<Q<1\) in the open slab.
- The integrand is analytic, so \(q\) is real and \(C^\infty\), in particular bounded and \(C^2\), throughout \((-1,1)\times\mathbb R^9\).
- Every derivative in a transverse coordinate is identically zero. Thus the \(0.3\sum_{i=2}^{10}x_i^2\) part of the potential contributes zero to the PDE without imposing any artificial condition at finite transverse coordinates.
- Evenness of the integrand gives \(Q(-x_1)=1-Q(x_1)\) and \(Q(0)=1/2\).

The bounded solution is also unique. The operator is the generator of the nonexplosive diffusion
\[
dX_t=-\nabla V(X_t)\,dt+\sqrt{2T}\,dB_t.
\]
Its autonomous \(X_{1,t}\) component exits the bounded interval \((-1,1)\) almost surely. Applying the stopped martingale representation to the difference of any two bounded \(C^2\) solutions with zero boundary limits gives zero everywhere. The unbounded transverse Ornstein--Uhlenbeck coordinates do not alter this exit event and remain finite at the exit time.

Dimensionally, \(q\) is dimensionless. In physical units the exponential is \((W(s)-W(0))/T\), an energy divided by an energy, while the length units from the two integrals cancel. The supplied coordinates and coefficients are already nondimensional.

## Ansatz development

Three successive constructions were evaluated on 4,001 equally spaced points in \([-1,1]\):

1. **Linear interpolation:** \(Q_1=(x_1+1)/2\). It enforces the boundary and range constraints, but not the generator equation.
2. **Normalized sigmoid:** \(Q_2=1/2+\tanh(\kappa x_1)/(2\tanh\kappa)\). Direct least-squares fitting of the PDE residual gives \(\kappa=3.3712912\). Independent log-flux and minimax fits give \(3.2245242\) and \(3.3740840\), respectively. The profile is close but cannot eliminate the structured residual.
3. **Theory-informed flux:** set \(Q_3'\propto\exp(ax_1^4+bx_1^2)\) and normalize its integral at the boundaries. Direct residual least squares and the scale-free log-flux equation both recover \((a,b)=(5,-10)\); a robust soft-\(L_1\) fit recovers \((5.00000009,-10.00000001)\). This is exactly \(e^{W/T}\) up to a constant and therefore produces the final quadrature.

The log-flux formulation fits
\[
T\frac{Q''}{Q'}-W'=0
\]
and avoids masking shape errors where \(Q'\) is small. Its fitted-Jacobian condition number was \(4.98\), versus \(5.98\) for direct residual fitting; both are well conditioned here and agree exactly. The agreement across direct, scale-free, and robust formulations is why the exponential-quartic flux is preferred over the fitted sigmoid.

## Performance

The residual reported below is \(R=TQ''-W'Q'\).

| Candidate | RMS \(R\) | max \(|R|\) | max \(|Q-Q_{\rm exact}|\) | Range |
|---|---:|---:|---:|---:|
| Linear | \(5.5198\times10^{-1}\) | \(7.6980\times10^{-1}\) | \(2.4869\times10^{-1}\) | \([0,1]\) |
| Tanh, direct-\(L_2\) fit | \(3.8133\times10^{-2}\) | \(6.6307\times10^{-2}\) | \(8.8110\times10^{-3}\) | \([0,1]\) |
| Exponential-quartic flux | \(5.99\times10^{-17}\) | \(3.33\times10^{-16}\) | \(1.11\times10^{-16}\) | \([0,1]\) |
| Final analytic derivative check | \(2.55\times10^{-17}\) | \(1.11\times10^{-16}\) | 0 | \([0,1]\) |

For the numerically stable shifted integrand, the normalization is
\[
Z_s=0.5894647265737843;
\]
for the unshifted integrand \(e^{5W}\), it is \(87.48432225035187\). The center and endpoint slopes are \(Q'(0)=1.6964543507\) and \(Q'(-1)=Q'(1)=0.01143061950\), so monotonicity is strict rather than merely numerical.

Additional checks were as follows:

- The maximum symmetry defect on the grid was \(5.11\times10^{-15}\).
- At 10,000 fixed-seed random points in the full 10D slab, including arbitrary finite transverse coordinates, the maximum analytic PDE residual was \(1.11\times10^{-16}\).
- Simpson quadrature with 4,001 points agreed with adaptive quadrature to \(1.78\times10^{-15}\) in normalization and \(7.62\times10^{-14}\) in the profile on an independent 101-point check grid.
- `ruff` passed, and both focused `pytest` tests passed.

## Diagnostic artifacts and files created

- `analyze_ansatz.py`: complete fixed-seed analysis, all three fitting iterations, robustness checks, tables, and figures.
- `test_ansatz.py`: endpoint, monotonicity, symmetry, and generator-equation tests.
- `diagnostics.json`: fitted parameters, alternative objectives, conditioning, and residual metrics.
- `quadrature_convergence.csv`: numerical convergence against adaptive quadrature.
- `candidate_profiles.png`: profile comparison for all three iterations and the final expression.
- `pde_residuals.png`: spatial residual structure for the candidate profiles.

The main difficulty was that an accurate sigmoid can visually mimic the committor while retaining a nonzero, structured PDE residual. Passing to the logarithmic derivative of the flux exposed the required quartic exponent and made the exact coefficients identifiable. The other subtlety was the unbounded transverse domain; the one-dimensional exit process and bounded-solution martingale argument resolve uniqueness without adding transverse boundary conditions. The quartic-exponential antiderivative is not elementary, so the definite-integral form is the most compact exact real expression. There are no open questions under the explicitly stated slab domain.

<review score="10">
**Final score: 10/10.** The problem statement supplies no numerical scoring rubric, so the score uses the following explicit correctness audit: PDE and formula $4/4$; boundary values and range $2/2$; boundedness, regularity, transverse domain, and uniqueness $2/2$; dimensional/parameter integrity $1/1$; reproducibility and claim accuracy $1/1$. Component sum: $4+2+2+1+1=10$.

The proposed quadrature is the exact solution. With $W(x_1)=(x_1^2-1)^2$ and
\[
Q'(x_1)=Z_s^{-1}e^{(W(x_1)-1)/T},
\]
direct differentiation gives $Q''=W'Q'/T$, hence $TQ''-W'Q'=0$ identically. Because all transverse derivatives of $q=Q(x_1)$ vanish, this is also the full ten-dimensional equation; the quadratic transverse part of $V$ introduces no omitted term. Positivity of the integrand and normalization over $[-1,1]$ establish $Q(-1)=0$, $Q(1)=1$, and $0<Q<1$ in the interior. The analytic integrand gives $C^\infty$ regularity, and normalization bounds the solution in $[0,1]$.

The treatment of the unbounded transverse directions is sound. The $x_1$ diffusion is autonomous and exits the bounded interval almost surely. For the difference of two bounded solutions, optional stopping at the exit time, followed by bounded convergence and the stated boundary limits, yields uniqueness; the transverse Ornstein--Uhlenbeck coordinates are nonexplosive and finite at that finite exit time. Thus no artificial condition at finite transverse coordinates is being smuggled in.

The expression is dimensionally consistent under the supplied nondimensional formulation. More generally, its exponent is the energy ratio $(W-W(0))/T$, and the length units of numerator and denominator cancel. Although the development fitted quartic coefficients, the final values are not hidden fitted parameters: expanding $(W-1)/T$ with $T=0.2$ fixes the exponent to $5x_1^4-10x_1^2$, while the constant shift cancels exactly in the quotient.

Independent verification reproduced the reported values at high precision: $Z_s=0.58946472657378612015\ldots$, $Q'(0)=1.69645435073344497\ldots$, and $Q'(\pm1)=0.0114306195016099000\ldots$. Substitution at independent points gave residuals at 60-digit roundoff. The supplied test suite passed (2 tests), `ruff` passed, and the tabulated double-precision values agree with the independent calculation. The final analytic residual check partly encodes the differential identity through its construction of $Q''$, but the displayed differentiation above independently proves that identity, so this does not weaken the conclusion. No constraint violation, scoring error, or unsupported material claim was found.
</review>
