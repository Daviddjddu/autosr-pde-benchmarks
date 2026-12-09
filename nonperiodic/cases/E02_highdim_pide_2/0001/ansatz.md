# Ansatz report: 25D additive-jump PIDE

## One sentence

The proposed globally defined solution is

\[
u(t,x)=\frac{\|x\|^2}{d}=\frac{\|x\|^2}{25}, \qquad 0\leq t\leq1, x\in\mathbb R^{25}.
\]

## Motivation and explanation

The terminal condition itself is the appropriate ansatz: the source term was constructed to equal all its spatial PIDE terms.  Put (r=\|x\|).  For the proposed (u),

\[
u_t=0,\qquad \nabla u=\frac{2x}{d},\qquad \nabla^2u=\frac{2I_d}{d}.
\]

The lower-bidiagonal matrix (L) has one unit diagonal entry and (d-1) unit subdiagonal entries, hence

\[
\operatorname{tr}(A)=\theta^2\operatorname{tr}(LL^T)=(2d-1)\theta^2.
\]

Consequently, the three non-time terms in the PIDE are

\[
\frac{\epsilon}{2}r x\cdot\nabla u=\frac{\epsilon}{d}r^3,
\qquad
\frac12\operatorname{tr}(A\nabla^2u)=\frac{(2d-1)\theta^2}{d},
\]

and

\[
\begin{aligned}
I[u]
&=\lambda\mathbb E\left[\frac{2x\cdot Z+\|Z\|^2}{d}-\frac{2Z\cdot x}{d}\right]\\
&=\frac{\lambda}{d}\mathbb E\|Z\|^2
=\lambda(m^2+s^2).
\end{aligned}
\]

Their sum is exactly the specified (F(x)), so (R=0) pointwise and (u(1,x)=\|x\|^2/d).  The expression contains no transcendental functions or dimensionally problematic additions: it is precisely the terminal quadratic scaled by the dimensionless count (d).  It is a polynomial in (x), hence is globally (C^\infty) in space and (C^1) in time.  Its jump integrand has at most quadratic growth in the Gaussian (Z), so its expectation is finite for every (x).

## Performance

I used three successive terminal-condition-preserving ansatz checks in `analyze_ansatz.py`, all evaluated on 240 deterministic radial space-time collocation points (seed `20261018`).

| Iteration | Ansatz family | Fitted added coefficient | Result |
|---|---|---:|---|
| 1 | (u_0=\|x\|^2/d) | none | Analytic residual; maximum absolute value (5.55\times10^{-17}) in double precision. |
| 2 | (u_0+a(1-t)) | (a=-1.25\times10^{-17}) | Direct least-squares residual fit selects zero. |
| 3 | ([1/d+b(1-t)]\|x\|^2) | (b=1.70\times10^{-19}) | Direct least-squares residual fit selects zero. |
| Diagnostic extension | (u_0+c(1-t)\|x\|^4) | (c=5.43\times10^{-22}) | A richer perturbation (with fixed-seed Gaussian jump Monte Carlo feature) also selects zero. |

The first result is the decisive one: it uses the exact Gaussian second moment, not sampling.  The perturbation fits use the residual formulation directly because the desired PDE residual is identically zero; logarithmic residual transforms are invalid at zero and would be less well conditioned.  The tiny nonzero fitted values arise solely from floating-point evaluation of the algebraically zero baseline.  The quartic Monte Carlo feature is only a robustness diagnostic; it is not used to establish the reported solution.

The numerical trace is `trace(A)=1.96`, agreeing with ((2d-1)\theta^2=49(0.2)^2).  `pytest` reports 3 passing tests and `ruff check` reports no issues.

## Artifacts

- `analyze_ansatz.py` — reproducible analytic residual derivation, three fitting loops, deterministic diagnostics, and assertions.
- `test_analyze_ansatz.py` — unit tests for the diffusion trace, forcing at the origin, and quadratic cancellation.
- `fit_summary.csv` — fitted coefficients and residual metrics quoted above.
- `residual_components.csv` — forcing and its three matching PIDE components across radial scales.
- `residual_diagnostics.png` — visual comparison of forcing cancellation and perturbation coefficient magnitudes.

There are no open modeling questions: the candidate is an exact classical solution under the supplied parameters.

<review score="10">
Final score: 10/10. The problem supplies feasibility requirements but no numerical scoring rubric; I therefore use a 10-point correctness total: PDE satisfaction 6/6, terminal condition 2/2, and global regularity/finiteness plus dimensional consistency 2/2, for 6+2+2=10.

The claimed formula is an exact solution. Independently, for \(u=\|x\|^2/d\), \(u_t=0\), \(\nabla u=2x/d\), and \(\nabla^2u=2I_d/d\). Since \(\operatorname{tr}(LL^T)=d+(d-1)=2d-1\), the diffusion contribution is \((2d-1)\theta^2/d\). The drift term is \(\epsilon\|x\|^3/d\). For the jump term, quadratic expansion cancels the linear \(Z\cdot\nabla u\) compensation exactly, leaving \(\lambda E\|Z\|^2/d=\lambda(m^2+s^2)\), because the 25 independent coordinates each have second moment \(m^2+s^2\). These three terms equal the specified \(F(x)\) pointwise, and \(u(1,x)=\|x\|^2/d\).

I reran the supplied checks rather than relying solely on the report: `pytest -q` gave 3 passing tests, `analyze_ansatz.py` gave \(\operatorname{tr}(A)=1.96\) and maximum double-precision residual \(5.551115123125783\times10^{-17}\), and `ruff check .` passed. This rounding-level residual is consistent with the exact algebraic cancellation, not a fitted approximation. The selected answer has no fitted or hidden model-selection parameters: \(d\), \(\epsilon\), \(\theta\), \(\lambda\), \(m\), and \(s\) are problem data, while the coefficient \(1/d\) is fixed by the terminal condition. The additional diagnostic fits are not part of the submitted formula and do not alter that conclusion.

No dimensional defect is apparent: \(d\) is dimensionless, \(u\) has the dimensions of \(\|x\|^2\), every PIDE contribution has the dimensions of \(F\), and there are no non-dimensionless elementary-function arguments. The polynomial is globally defined and \(C^1\) in time and \(C^2\) in space (indeed smoother); its compensated jump integrand is quadratic in a Gaussian vector, so its expectation is finite for every \(x\). No critical issue, unsupported performance claim, data leakage, or constraint violation was found.
</review>
