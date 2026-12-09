## One sentence

The exact globally defined solution is $u(t,x)=\|x\|^2/100$ for $0\le t\le1$.

## Motivation and explanation

Use the terminal quadratic as the spatial ansatz, initially allowing the smallest
time-dependent extension compatible with it:

$$u_c(t,x)=\frac{\|x\|^2}{d}+c(1-t),\qquad d=100.$$

This parameterization satisfies the terminal condition for every real $c$.  Its
derivatives are

$$\partial_tu_c=-c,\qquad \nabla u_c=\frac{2x}{d},\qquad \Delta u_c=2.$$

For any jump vector $Z$, compensation removes the term linear in $Z$ exactly:

$$u_c(t,x+Z)-u_c(t,x)-Z\mathbin{\cdot}\nabla u_c(t,x)=\frac{\|Z\|^2}{d}.$$

The coordinates are independent with $E[Z_i^2]=m^2+s^2$, hence

$$I[u_c]=\lambda\frac{E\|Z\|^2}{d}=\lambda(m^2+s^2).$$

Because $A=\theta^2I_d$, the diffusion term is

$$\frac12\operatorname{trace}(A\nabla^2u_c)=\theta^2.$$

Therefore the residual is

$$R[u_c]=-c+\theta^2+\lambda(m^2+s^2)-F(x)=-c.$$

The PDE fixes $c=0$, yielding the stated ansatz.  This is dimensionally
consistent: $u$, the forcing, diffusion term, and jump term all have the same
units; the compensated expression is quadratic in the spatial/jump coordinate.
It is polynomial in $x$, so the Gaussian jump expectation is finite globally.
It is time independent (therefore $C^1$ in time), spatially polynomial
(therefore $C^2$), and satisfies the terminal condition pointwise.

I used three progressively independent checks:

1. The time-affine quadratic family above fixes the only free coefficient to
   $c=0$ analytically, rather than fitting a poorly identified numerical time
   coefficient.
2. The Gaussian second moment gives the exact compensated jump operator.
3. Random-point finite differences independently recover $\Delta u=2$, and
   seeded Monte Carlo independently estimates the jump operator.

The analytic formulation is preferred over sampled fitting because every term
is a low-degree polynomial and the stipulated forcing equals the exact analytic
sum.  A sampled fit would add avoidable uncertainty without identifying any
additional parameter.

## Performance

With $\lambda=0.3$, $m=1$, $s=0.01$, and $\theta=0.3$:

$$I[u]=0.30003,\qquad \tfrac12\operatorname{trace}(A\nabla^2u)=0.09,
\qquad F=0.39003,$$

so the analytic PDE residual is exactly zero.  The reproducible diagnostic used
12 standard-normal spatial points and 40,000 Gaussian jumps per point (fixed
seed 20261018).  The maximum absolute finite-difference Laplacian error was
$2.55\times10^{-8}$.  The largest absolute Monte-Carlo PDE residual was
$7.08\times10^{-6}$, or $2.36$ estimated standard errors, consistent with
sampling variability across 12 tests.

## Artifacts

- `analyze_ansatz.py` — reproducible three-stage analytic/numerical validation;
  it uses no added dependencies and passes `ruff check`.
- `summary.csv` — principal exact and numerical diagnostic values.
- `diagnostics.csv` — the per-point numerical results.
- `jump_diagnostic.png` — Monte-Carlo jump estimates with 95% intervals against
  the analytic value; the plot states the ansatz and fitted time slope.

Run from this directory with:

```bash
timeout 600 /autosr/.venv/bin/python analyze_ansatz.py
```

## Open questions

None.  The solution is exact under the stated interpretation that the jump
coordinates jointly have independent $N(m,s^2)$ distributions.

<review score="100">
Final score: **100/100**.  The problem statement supplies no numerical scoring
rule or component weights; to make the required score auditable, this review
uses 60 points for exact PDE/terminal satisfaction, 20 for stated analytic
constraints (regularity, global definition, and integrability), and 20 for
verification and parameter integrity.  Component sum: $60+20+20=100$.

**PDE and terminal condition (60/60).**  Direct differentiation gives
$u_t=0$, $\nabla u=2x/100$, and $\Delta u=2$.  For each jump vector,
the compensated increment is $\lVert Z\rVert^2/100$.  Independence and the
given marginal second moment yield
$I[u]=0.3\,E\lVert Z\rVert^2/100=0.3(1^2+0.01^2)=0.30003$.
The diffusion contribution is $\tfrac12(0.3)^2\Delta u=0.09$; their sum is
$0.39003=F$.  Thus the residual is identically zero for every $(t,x)$, not
merely at the sampled points.  The formula at $t=1$ is exactly
$\lVert x\rVert^2/100$.

**Constraints and dimensions (20/20).**  The polynomial is globally defined,
$C^1$ in time and $C^2$ in space (including at the terminal time), and its
Gaussian compensated-jump expectation is finite.  With $[x]=[Z]=L$ and
$[t]=T$, $[u]=L^2$, $[\lambda]=T^{-1}$, and
$[\theta^2]=L^2T^{-1}$, every term in the PIDE and $F$ has units $L^2T^{-1}$;
the argument-free quadratic expression inside the expectation has units
$L^2$.  No dimensional inconsistency is present.

**Verification and parameter integrity (20/20).**  Re-running
`analyze_ansatz.py` reproduced its analytic values, zero exact residual,
maximum finite-difference Laplacian error $2.55\times10^{-8}$, and maximum
Monte-Carlo residual $7.08\times10^{-6}$ (largest $2.36$ reported jump
standard errors).  `ruff check analyze_ansatz.py` also passed.  The numerical
checks are supplementary rather than evidence for the exact claim, which is
already established algebraically.  The final expression contains no fitted
coefficient: $d=100$ and the quadratic terminal form are specified by the
problem, while the intermediate $c$ is analytically forced to exactly zero.
No ancestor or sibling candidates exist in the supplied run, and the supplied
files show no cross-candidate selection or hidden fitted exponent/constant.

No unsupported performance claim, data leakage, or scoring arithmetic error
was found.  The only reporting caveat is that the candidate calls the
Monte-Carlo checks “independent”; they are useful numerical confirmations but
share the same implemented candidate and known analytic target.  This does not
affect the exact derivation or score.
</review>
