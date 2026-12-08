## One sentence

The first eigenpair is exactly
\[
\boxed{\begin{aligned}
\lambda&=a_0(5/2),\\
\psi(x)&=C\operatorname{ce}_0(x,5/2),\\
C&=[\frac{1}{2\pi}\int_0^{2\pi}\operatorname{ce}_0(t,5/2)^2 dt]^{-1/2}
\end{aligned}},
\]
where $a_0(q)$ and $\operatorname{ce}_0(x,q)$ are the even Mathieu characteristic value and function, respectively.

## Motivation and explanation

Writing the eigenvalue equation as
\[
\psi''+[\lambda-5\cos(2x)]\psi=0
\]
puts it in the standard Mathieu form $y''+[a-2q\cos(2x)]y=0$ with $q=5/2$ and $a=\lambda$. The lowest periodic eigenfunction is the positive, even, $\pi$-periodic Mathieu function $\operatorname{ce}_0$. It is therefore also $2\pi$-periodic. The explicit factor $C$ removes any ambiguity between library normalization conventions and gives
\[
\int_0^{2\pi}\psi(x)^2 dx=2\pi.
\]
This is an exact special-function expression, not a fitted empirical model. The problem is nondimensional: $x$, the Mathieu argument, and $q=5/2$ are dimensionless, while every term in the eigenvalue equation has the same scaled units.

For use where Mathieu functions are unavailable, the selected elementary ansatz is the four-term Rayleigh--Ritz approximation
\[
\boxed{\begin{aligned}
\lambda_4={}&-2.15307622642466,\\
\psi_4(x)={}&0.851857923308+\sqrt{2}[
-0.518766073743\cos(2x)\\
&+0.0720938498123\cos(4x)
-0.00472398669667\cos(6x)].
\end{aligned}}
\]
The coefficients are expressed in the RMS-orthonormal basis $\phi_0=1$, $\phi_n=\sqrt{2}\cos(2nx)$, so their squared sum is one (up to the displayed rounding) and the required normalization is built in. This approximation remains strictly positive on the sampled domain; its minimum is $0.213487$.

The Ritz coefficients come from the smallest eigenpair of the tridiagonal Hamiltonian
\[
\begin{aligned}
H_{00}&=0, & H_{nn}&=4n^2,\\
H_{01}=H_{10}&=\frac{5}{\sqrt{2}}, & H_{n,n+1}=H_{n+1,n}&=\frac{5}{2}, & n&\geq1.
\end{aligned}
\]
This formulation respects the exact reflection and translation symmetries, and its eigenvalue is a variational upper bound. A converged numerical expansion of the exact normalized state begins
\[
\psi(x)=0.851857533-0.733646402\cos(2x)+0.101958449\cos(4x)-0.00669747978\cos(6x)+0.000253339774\cos(8x)-\cdots.
\]

## Ansatz iterations and fitting formulations

Three successive families were tested against a 20-mode Fourier--Galerkin reference:

1. The positive one-parameter form $N\exp[-b\cos(2x)]$ was fitted by wavefunction least squares, log-wavefunction least squares, and direct Rayleigh-energy minimization. These gave $b=0.906112$, $0.992059$, and $0.877415$, respectively. Even the best wavefunction fit had RMS error $4.39\times10^{-2}$; the family is too rigid.
2. The positive two-parameter form $N\exp[-b\cos(2x)+c\cos(4x)]$ reduced the wavefunction-fit RMS error to $8.52\times10^{-3}$ at $(b,c)=(0.998266,-0.0892359)$. Direct energy fitting gave $(0.987061,-0.0823373)$ and a slightly better energy but a slightly worse wavefunction. Log fitting overweights the small barrier-region values and was worse on both global RMS error and energy. Parameters from all three objectives were stable from 512 through 32768 uniform grid points, so the objective dependence is structural rather than numerical instability.
3. Symmetry-adapted Fourier Rayleigh--Ritz ansatzes were then tested. Three terms lowered RMS error to $4.79\times10^{-3}$; four terms lowered it to $1.80\times10^{-4}$. The linear symmetric eigenproblem is well-conditioned at these truncations and directly targets the governing operator, so the four-term form is the preferred elementary approximation. The exact Mathieu expression is preferred whenever special functions are allowed.

## Performance

The reference eigenvalue is
\[
\lambda=a_0(5/2)=-2.15307834204174.
\]
An independent 20-mode spectral calculation gives $-2.15307834204170$, agreeing within $4\times10^{-14}$. The special-function ansatz satisfies the ODE, periodic boundary condition, and normalization exactly (apart from numerical evaluation error).

| Candidate | $\lambda$ | $\lambda-\lambda_{\rm ref}$ | RMS $\psi$ error | Max $\psi$ error | RMS PDE residual |
|---|---:|---:|---:|---:|---:|
| $N e^{-b\cos 2x}$, wavefunction fit | -2.1179521144 | $3.51\times10^{-2}$ | $4.39\times10^{-2}$ | $7.16\times10^{-2}$ | $8.19\times10^{-1}$ |
| $N e^{-b\cos 2x+c\cos 4x}$, wavefunction fit | -2.1504447361 | $2.63\times10^{-3}$ | $8.52\times10^{-3}$ | $1.51\times10^{-2}$ | $3.18\times10^{-1}$ |
| 3-term Ritz | -2.1522326263 | $8.46\times10^{-4}$ | $4.79\times10^{-3}$ | $7.92\times10^{-3}$ | $1.79\times10^{-1}$ |
| **4-term Ritz** | **-2.1530762264** | **$2.12\times10^{-6}$** | **$1.80\times10^{-4}$** | **$2.79\times10^{-4}$** | **$1.18\times10^{-2}$** |
| Exact Mathieu | -2.1530783420 | 0 | 0 | 0 | 0 |

The four-term residual is almost entirely the first omitted Fourier component generated when $5\cos(2x)$ multiplies the $\cos(6x)$ term. Adding one more Ritz term reduces the eigenvalue error to $1.96\times10^{-9}$, while six terms reach about $4\times10^{-13}$. Thus the truncation error is regular and rapidly convergent rather than a fitted-data artifact.

## Diagnostic artifacts

- `analyze_ansatz.py`: reproducible reference solve, three ansatz iterations, alternative objectives, sensitivity analysis, tables, and plots.
- `test_ansatz.py`: normalization, symmetry, variational, and convergence tests.
- `candidate_metrics.csv`: complete metrics and fitted coefficients for eight candidate/objective combinations.
- `convergence.csv`: Fourier truncation convergence against $a_0(5/2)$.
- `fit_sensitivity.csv`: grid-resolution sensitivity for all two-exponential objectives.
- `profile_samples.csv`: independent point samples of the reference and four-term approximation.
- `parity_ritz4.png`: parity plot annotated with the current ansatz and fitted coefficients.
- `error_residual_ritz4.png`: spatial wavefunction error and PDE residual.

The analysis script passes `ruff`, and all four focused tests pass under `pytest`.

## Difficulties and open questions

The main practical issue was that Mathieu-function libraries use differing eigenfunction normalizations; defining $C$ by its integral resolves this exactly. The nonlinear exponential coefficients also changed with the fitting objective, which was resolved by using the variational operator formulation rather than treating sampled wavefunction values as generic regression data. There are no open mathematical questions for the stated nondimensional problem; the only downstream choice is whether the consumer accepts the exact Mathieu special function or requires the supplied elementary surrogate.

<review score="10">
Final score: **10/10**. The problem supplies no explicit numerical rubric, so the total uses a transparent 10-point audit: mathematical correctness 4/4, satisfaction of boundary/normalization/dimensional constraints 2/2, quantitative evidence 2/2, reproducibility 1/1, and clarity 1/1. Component sum: $4+2+2+1+1=10$.

**Correctness (4/4).** Substitution into the standard Mathieu equation is exact: $-\psi''+5\cos(2x)\psi=\lambda\psi$ becomes $\psi''+[\lambda-2(5/2)\cos(2x)]\psi=0$. Thus $\lambda=a_0(5/2)$ and $\psi\propto\operatorname{ce}_0(x,5/2)$ solve the equation. The ground-state identification is also correct. An independent full $2\pi$-periodic Fourier calculation, including even/odd and sine/cosine sectors rather than only the candidate's symmetry-adapted sector, gave the lowest eigenvalues $-2.1530783420417$, $-2.0763315058288$, and $2.4959307464469$; hence the stated $a_0(5/2)$ value is the global first eigenvalue. Positivity/uniqueness of the one-dimensional periodic ground state is consistent with the even, $\pi$-periodic $\operatorname{ce}_0$ choice.

**Constraints (2/2).** The Mathieu function is $\pi$-periodic and therefore satisfies the requested $2\pi$ periodic boundary condition. The displayed factor $C=[(2\pi)^{-1}\int_0^{2\pi}\operatorname{ce}_0^2]^{-1/2}$ implies $\int_0^{2\pi}\psi^2=2\pi$ exactly. The sign remains immaterial to the eigenpair. Under the nondimensional formulation given in the problem, $x$ and $q=5/2$ are dimensionless, the transcendental-function arguments are dimensionless, and the equation is dimensionally consistent. There is no **CRITICAL** dimensional issue.

**Quantitative evidence (2/2).** Re-running `analyze_ansatz.py` reproduced $a_0(2.5)=-2.153078342041735$ and the 20-mode spectral result $-2.153078342041699$, a difference of $3.6\times10^{-14}$. The four-term values also reproduce: eigenvalue error $2.1156171\times10^{-6}$, RMS wavefunction error $1.7959145\times10^{-4}$, maximum error $2.7874563\times10^{-4}$, and RMS PDE residual $1.1809967\times10^{-2}$. Here “RMS” is implemented as $\sqrt{\operatorname{mean}(e^2)}$, equivalent to the normalized continuous $L^2$ norm $[(2\pi)^{-1}\int e^2]^{1/2}$ on the uniform periodic grid; it is not mislabeled MSE. With the displayed rounded coefficients, an independent $2^{18}$-point calculation gives $\int\psi_4^2dx=6.283185307182194$ versus $2\pi=6.283185307179586$, and reproduces the residual RMS. The variational upper-bound sign and the reported 3-to-6-term convergence are correct.

**Reproducibility (1/1).** The analysis completed without error, all four focused tests passed, and `ruff` reported no violations. The tabulated metrics agree with the regenerated CSV artifacts and direct checks. The Fourier reference is sufficiently converged for every reported digit relevant to the comparisons.

**Clarity and caveats (1/1).** The primary answer cleanly separates the exact special-function solution from the optional elementary Ritz surrogate. The exact answer has no fitted parameter: $q=5/2$ follows algebraically from the specified potential and $C$ is fixed by the required normalization. The four-term truncation order was selected after comparing several truncations, so it is a model-selection choice, while its coefficients are variational outputs rather than independent empirical fit parameters; this does not affect the exact primary answer, and the problem defines no complexity or parameter-count penalty. No ancestor or sibling candidates were present for an additional cross-candidate parameter-selection audit.
</review>
