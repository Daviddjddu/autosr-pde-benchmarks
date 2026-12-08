## One sentence

The proposed exact ansatz is

$$
u(t,x)=\frac{\|x\|^2}{100}, \qquad 0\leq t\leq 1,\quad x\in\mathbb R^{100}.
$$

## Motivation and explanation

Write $q(x)=\|x\|^2/d$ with $d=100$. The terminal condition is exactly $q$, so the first candidate family was the smallest terminal-preserving extension, $u=q+c(1-t)$. Its residual is $-c$, which immediately gives $c=0$.

The spatial derivatives of the resulting candidate are

$$
u_t=0,\qquad \nabla u=\frac{2x}{d},\qquad \nabla^2u=\frac{2}{d}I_d,\qquad \Delta u=2.
$$

Consequently, the diffusion term is

$$
\frac12\operatorname{trace}(\theta^2I_d\nabla^2u)=\theta^2=0.09.
$$

The compensated jump difference simplifies pointwise before taking any expectation:

$$
u(t,x+Z)-u(t,x)-Z\mathbin{\cdot}\nabla u(t,x)
=\frac{\|Z\|^2}{d}.
$$

Since the coordinates are independent with $Z_i\sim N(m,s^2)$,

$$
\mathbb E\frac{\|Z\|^2}{d}=m^2+s^2=1.0001,
$$

and hence

$$
I[u]=\lambda(m^2+s^2)=0.30003.
$$

The complete residual is therefore

$$
R=0+0.09+0.30003-0.39003=0
$$

for every $(t,x)$. Also $u(1,x)=\|x\|^2/100$ exactly.

### Three ansatz iterations

1. **Terminal-preserving scalar correction:** For $u=q+c(1-t)$, direct residual matching gives $R=-c$ and thus $c=0$.
2. **Radial quadratic family:** For $u=a(t)q+b(t)$, symbolic generator evaluation gives

   $$
   R=a'(t)q+b'(t)+(a(t)-1)F.
   $$

   Matching the coefficient of $q$ and the constant part, together with $a(1)=1$ and $b(1)=0$, gives $a=1$ and $b=0$. This checks that no time-dependent radial correction is needed.
3. **Anisotropic quadratic-linear family:** For

   $$
   u=\sum_i a_i(t)x_i^2+\sum_i\ell_i(t)x_i+c(t),
   $$

   coefficient matching in all $x_i^2$, $x_i$, and constant terms, followed by the terminal constraints, gives $a_i=1/d$, $\ell_i=0$, and $c=0$. Thus allowing coordinate-specific or linear terms does not improve the ansatz.

These are three complementary fitting formulations: direct scalar residual matching, symbolic radial coefficient matching, and full diagonal quadratic-linear coefficient matching. Because the governing moments and terminal data determine all coefficients exactly, statistical parameter fitting would only add sampling error.

### Regularity, integrability, and dimensions

The candidate is real and globally defined, is $C^\infty$ in both variables, and is therefore $C^1$ in time and $C^2$ in space on the requested domain. Its jump integrand reduces to $\|Z\|^2/d$, whose expectation is finite for a Gaussian vector. The expression adds no quantities of unlike dimension: $u$ has the same squared-spatial-unit dimension as the terminal data, while the diffusion and jump-generator terms both have the dimension of $u$ per unit time. The two pieces of $F$ have precisely that same dimension.

## Performance

The symbolic residual is identically zero and the terminal error is identically zero. A fixed-seed stress evaluation at 10,000 random spatial points also had maximum absolute moment-reduced residual $0.0$ in double precision.

As an independent check of the analytic jump moment, Monte Carlo estimates were evaluated at 100, 1,000, 10,000, and 100,000 samples. At 100,000 samples the estimated jump term was $0.30003032223794107$, an error of $3.22\times10^{-7}$ from $0.30003$, versus an estimated one-standard-error uncertainty of $1.89\times10^{-6}$.

A numerical robustness check found an important implementation issue rather than a mathematical defect. Directly computing $q(x+Z)-q(x)-Z\cdot\nabla q(x)$ loses precision for extremely large $\|x\|$ because large terms cancel. The algebraically equivalent form $\|Z\|^2/d$ is independent of $x$ and stable, so it is the preferred evaluation of the jump integrand.

## Artifacts

- `analysis.py`: complete fixed-seed symbolic, Monte Carlo, residual, and cancellation analysis.
- `test_analysis.py`: unit tests for the forcing decomposition, compensated-increment identity, and exact symbolic residual.
- `candidate_iterations.csv`: the three candidate families and their conclusions.
- `diagnostics.json`: exact constants and headline diagnostic values.
- `jump_mc_convergence.csv`: independent Monte Carlo convergence results.
- `floating_point_cancellation.csv`: stable-versus-direct evaluation errors over $\|x\|=10^{-6}$ through $10^{12}$.
- `residual_diagnostics.png`: diagnostic plot of Monte Carlo convergence and cancellation sensitivity.

Reproduction commands, each run under the required wall-clock limit, are:

```bash
timeout 600 /autosr/.venv/bin/python analysis.py
timeout 600 /autosr/.venv/bin/python -m pytest -q
timeout 600 /autosr/.venv/bin/python -m ruff check analysis.py test_analysis.py
```

All three tests pass and Ruff reports no issues. No open mathematical questions remain for this candidate; it satisfies the PIDE and terminal condition exactly.

<review score="10.0">
Because neither `problem.md` nor the project manual specifies a numerical scoring rule, this review uses an explicit 10-point rubric: PDE correctness (6.0), terminal condition plus admissibility (2.0), evidentiary support and reproducibility (1.5), and dimensional/structural consistency (0.5).

**PDE correctness: 6.0/6.0.** The central calculation is exact. For \(u=\|x\|^2/100\), \(u_t=0\), \(\nabla u=2x/100\), and \(\nabla^2u=2I_{100}/100\). Hence the diffusion contribution is
\[
\tfrac12\operatorname{tr}(\theta^2I_{100}\nabla^2u)=\theta^2=0.09.
\]
Expanding the quadratic gives the pointwise identity
\[
u(x+Z)-u(x)-Z\cdot\nabla u(x)=\|Z\|^2/100,
\]
so independence is more than sufficient and
\[
I[u]=\lambda\,\mathbb E[\|Z\|^2/100]
=\lambda(m^2+s^2)=0.30003.
\]
Therefore the residual is exactly \(0.09+0.30003-F=0\), not merely small on sampled points. An independent rational-arithmetic recomputation yielded \(F=39003/100000\), diffusion \(=9/100\), jump \(=30003/100000\), and residual \(0\).

**Terminal condition and admissibility: 2.0/2.0.** The terminal value is identically \(\|x\|^2/100\). The polynomial candidate is real, globally defined, smooth in time and space (in particular it meets the stated \(C^1_t,C^2_x\) requirements), and continuous at \(t=1\). Its compensated jump integrand is \(\|Z\|^2/100\), which has finite expectation under the stated Gaussian law.

**Evidence and reproducibility: 1.5/1.5.** I reran the supplied tests: all 3 passed. Ruff also passed. The reported Monte Carlo row is reproduced by the artifact: at \(n=100{,}000\), the estimate is \(0.30003032223794107\), its error is \(3.222379411083054\times10^{-7}\), and its estimated standard error is \(1.888621360574281\times10^{-6}\). The floating-point cancellation warning is accurately documented and does not affect the analytic identity. The randomized zero-residual check is redundant rather than independent evidence, because it evaluates an already reduced constant expression, but the exact derivation is sufficient.

**Dimensional and structural consistency: 0.5/0.5.** With the standard PIDE units \([\theta^2]=x^2/t\), \([\lambda]=1/t\), and \([m]=[s]=x\), every generator term and \(F\) has units \(x^2/t\), while \(u\) has units \(x^2\). No data-selected free parameter is hidden in the final expression: the factor \(1/100\) is imposed by the terminal condition and the stated dimension.

**Final score: 10.0/10.0.** Component sum: \(6.0+2.0+1.5+0.5=10.0\). No substantive mathematical error, constraint violation, unsupported metric claim, or parameter-count issue was found.
</review>
