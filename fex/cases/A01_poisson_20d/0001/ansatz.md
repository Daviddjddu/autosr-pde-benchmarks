## One sentence

The proposed ansatz is the parameter-free exact solution
\[
u(x)=\frac{1}{2}\sum_{i=1}^{20}x_i^2.
\]

## Motivation and explanation

The boundary datum itself is the natural first candidate: set
\(g(x)=\frac12\sum_{i=1}^{20}x_i^2\). Since
\[
\frac{\partial^2 g}{\partial x_i^2}=1,
\qquad
\Delta g=20,
\qquad
-\Delta g=-20=-d,
\]
it satisfies the differential equation at every interior point. Its trace is
exactly the prescribed value on every boundary face (indeed, the same equality
holds throughout the closed cube).

This candidate is also unique, not merely a good fit. If \(u\) is any solution
and \(w=u-g\), then
\[
-\Delta w=0 \quad\text{in }\Omega,
\qquad
w=0 \quad\text{on }\partial\Omega.
\]
The maximum principle gives \(w=0\), hence \(u=g\). There are no fitted
coefficients and no extrapolation ambiguity. The problem is stated on the
nondimensional cube \((-1,1)^{20}\), so all additions and derivatives in the
formula are dimensionally consistent as written.

## Performance

Three successive candidate/evaluation loops were used.

1. **Isotropic quadratic:** \(u=a\sum_i x_i^2+c\). Raw joint collocation,
   dimensionless relative collocation, and a boundary-first/PDE-check
   formulation all recovered \(a=0.5\) and \(c=0\) to floating-point accuracy.
   Across 10,000 independent boundary test points, the worst maximum absolute
   error among the three formulations was \(6.58\times10^{-14}\); the largest
   absolute PDE residual was \(2.49\times10^{-13}\). Design-matrix condition
   numbers were 37.6--43.5. The boundary-first formulation recovered both
   boundary and PDE residuals as numerical zero.

2. **Anisotropic stress test:**
   \(u=c+\sum_i l_i x_i+\sum_i q_i x_i^2\), with 41 nominal parameters.
   Raw, relative, and boundary-first formulations were fitted using 8,000
   boundary points and tested on 20,000 new points. All fits returned
   \(q_i=0.5\), \(l_i=0\), and \(c=0\) to about \(10^{-15}\). The largest test
   boundary error was \(6.22\times10^{-15}\), the largest PDE residual was
   \(1.78\times10^{-14}\), and condition numbers were 11.6--13.0. Thus the data
   do not support anisotropy or odd terms.

3. **Theory-reduced exact candidate:** symbolic differentiation gave
   \(\Delta u=20\) and an identically zero PDE residual. Symbolic traces were
   checked on all 40 signed faces and were identically zero relative to \(g\).
   The maximum-principle argument above then establishes global uniqueness.

The parameter-free symbolic formulation is preferred because its residuals
vanish algebraically, whereas the tiny numerical residuals in the fitted
versions are solely roundoff. The alternative fit objectives agree, so the
choice of raw versus relative residuals does not change the scientific result.
Sensitivity checks also show why both constraints matter: constant and
harmonic-anisotropic perturbations retain the PDE but violate the boundary
data, while \(\prod_i(1-x_i^2)\) preserves every boundary face but introduces a
PDE residual of \(40\epsilon\) at the origin when added with amplitude
\(\epsilon\).

There were no unresolved modeling difficulties or open questions: recognizing
that the supplied boundary polynomial already has the required Laplacian turns
the apparent 20-dimensional fitting problem into an exact verification.

## Artifacts

- `iteration1_isotropic.py`: reproducible isotropic fit with three objectives.
- `iteration1_metrics.json`: fitted coefficients, conditioning, and train/test
  residuals.
- `iteration1_diagnostics.png`: coefficient-recovery and held-out-residual plot.
- `iteration2_anisotropic.py`: 41-parameter anisotropic robustness test.
- `iteration2_metrics.json`: held-out errors, PDE errors, coefficient errors,
  and conditioning.
- `iteration2_coefficients.csv`: every fitted coefficient under each objective.
- `iteration2_diagnostics.png`: linear and anisotropic coefficient diagnostics.
- `iteration3_exact.py`: symbolic proof checks and perturbation sensitivity.
- `iteration3_verification.json`: exact residual and uniqueness summary.
- `iteration3_sensitivity.png`: boundary-preserving bubble PDE residual.
- `test_ansatz.py`: deterministic regression tests for the PDE and boundary
  trace.

All stochastic diagnostics use the fixed seed `20261018` and the supplied
problem environment.

<review score="1.0">
Final score: **1.0/1.0**. The problem statement supplies no explicit scoring
scale or component weights, so this uses a normalized exact-correctness score:
PDE and regularity **0.5/0.5**, plus boundary condition and uniqueness
**0.5/0.5**, for a total of **1.0/1.0**.

The candidate is the exact classical solution. It is a polynomial and hence
belongs to \(C^2(\Omega)\cap C(\overline\Omega)\). Direct differentiation gives
\(\partial_{x_i x_i}u=1\), so \(\Delta u=20\) and
\(-\Delta u=-20=-d\) identically. Because the proposed expression is exactly
the stated function \(g\), its trace agrees with \(g\) on the entire boundary,
not merely at sampled points. For any other solution, the difference is
harmonic, continuous on the closed bounded cube, and zero on its boundary;
the maximum principle therefore proves uniqueness.

The symbolic verification was rerun successfully: the PDE residual is exactly
zero and all 40 signed face substitutions give zero boundary residual. The two
numerical fitting scripts were also rerun. Their saved metrics agree with the
claims: iteration 1 has worst held-out maximum boundary error
\(6.5725\times10^{-14}\), largest PDE-residual magnitude
\(2.4869\times10^{-13}\), and condition numbers 37.59--43.46; iteration 2 has
corresponding values \(6.2172\times10^{-15}\),
\(1.7764\times10^{-14}\), and 11.62--13.01. The regression suite passes (2/2
tests). These floating-point fits are corroborative rather than necessary for
the exact conclusion.

The final expression has no fitted or hidden model-selection parameter: the
coefficient \(1/2\), quadratic power, and sum over 20 coordinates are fixed
directly by the supplied boundary datum and PDE. It is dimensionally
consistent whether the coordinates are regarded as nondimensional, as the
candidate does, or as carrying a common length unit (then \(u\) has units of
length squared and its Laplacian is dimensionless). No data leakage,
constraint violation, systematic error, unsupported metric claim, or material
evidence gap was found. The sole review caveat is that the requested scoring
rule is absent from the problem statement; the normalized convention above is
therefore explicit rather than inferred.
</review>
