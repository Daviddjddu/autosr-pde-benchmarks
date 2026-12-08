## One sentence

The proposed ansatz is the parameter-free polynomial
\[
u(x)=\frac{1}{2}\sum_{i=1}^{20}x_i^2.
\]

## Motivation and explanation

Let
\[
q(x)=\frac{1}{2}\sum_{i=1}^{20}x_i^2.
\]
For every coordinate, \(\partial_{x_i x_i}q=1\), so
\[
-\Delta q=-\sum_{i=1}^{20}1=-20=-d
\]
throughout \(\Omega=(-1,1)^{20}\). Also, \(q=g\) identically on the entire
boundary (in fact, this identity holds on all of \(\mathbb R^{20}\)). Thus the
ansatz satisfies both conditions exactly and is a polynomial, hence belongs to
\(C^2(\Omega)\cap C(\overline\Omega)\).

The expression is also the unique solution. If \(u\) is any solution and
\(w=u-q\), then \(\Delta w=0\) in \(\Omega\) and \(w=0\) on
\(\partial\Omega\). The maximum principle applied to \(w\) and \(-w\) gives
\(w=0\), so \(u=q\).

All terms in the sum have the same dimensions. If the coordinates have length
units, then \(u\) has squared-length units and applying the Laplacian produces
a dimensionless right-hand side; if the normalized cube coordinates are
treated as dimensionless, all quantities are dimensionless. No transcendental
arguments or fitted coefficients introduce a dimensional inconsistency.

### Three ansatz iterations

1. **Isotropic quadratic:** I first used
   \(u_1=a\sum_i x_i^2+c\). Three fitting formulations were compared on 6,000
   fixed-seed boundary samples: a raw joint PDE/boundary residual, a
   dimensionless balanced residual, and a staged fit. All recovered
   \(a=1/2,c=0\). The staged formulation is best conditioned here because the
   PDE fixes \(a=1/2\) algebraically before the boundary fixes \(c=0\); it does
   not require choosing an arbitrary relative loss weight.
2. **PDE-compatible harmonic correction:** I enlarged the model to
   \(u_2=\frac12\sum_i x_i^2+c+b\mathbin{\cdot}x\). The affine addition is
   harmonic, so this iteration tests whether the boundary supports any
   nontrivial low-order homogeneous solution. Boundary least squares returned
   \(c=0\) and \(\max_i|b_i|=0\) to machine representation. Analytically, the
   full boundary condition also forces this correction to vanish.
3. **Exact parameter-free ansatz:** Removing the unsupported correction leaves
   \(u=\frac12\sum_i x_i^2\). Direct symbolic differentiation and exact
   boundary substitution give zero residuals everywhere, not only at the
   sampled diagnostic points.

The raw joint formulation can be sensitive to how many times the constant PDE
residual is replicated, while a normalized joint formulation depends on the
chosen scales. Those issues do not bias this noise-free problem because a
common zero of both residuals exists. Their small nonzero reported errors are
optimizer stopping/roundoff effects. The staged formulation and the final
analytic verification avoid both weighting and conditioning ambiguities.

## Performance

The reproducible evaluation used NumPy seed 20261018, 6,000 uniformly selected
boundary-face samples, and 2,000 independent interior samples.

| Candidate / formulation | Boundary RMSE | Boundary max abs. | PDE max abs. |
|---|---:|---:|---:|
| Isotropic quadratic, raw joint | \(5.64\times10^{-15}\) | \(5.77\times10^{-15}\) | \(0\) |
| Isotropic quadratic, dimensionless balanced | \(8.51\times10^{-13}\) | \(8.96\times10^{-13}\) | \(3.46\times10^{-13}\) |
| Isotropic quadratic, staged | \(0\) | \(0\) | \(0\) |
| Quadratic plus affine harmonic correction | \(0\) | \(0\) | \(0\) |
| Final exact ansatz | \(0\) | \(0\) | \(0\) |

For the perturbation \(a=1/2+\delta\), the PDE residual is exactly
\(-2d\delta=-40\delta\). The saved sensitivity sweep over
\(\delta\in[-0.02,0.02]\) has a unique zero at \(\delta=0\); for example,
\(|\delta|=10^{-3}\) produces PDE max error \(0.04\) and sampled boundary RMSE
\(7.46\times10^{-3}\). This confirms that the recovered curvature is sharply
identified by both constraints.

## Artifacts

- `evaluate_ansatz.py`: fixed-seed sampling, three iterations, alternative fit
  formulations, metric export, sensitivity analysis, and plotting.
- `test_ansatz.py`: tests for boundary sampling and coefficient recovery.
- `iteration_metrics.csv`: residual metrics for every iteration/formulation.
- `fitted_coefficients.csv`: recovered quadratic and affine coefficients.
- `coefficient_sensitivity.csv`: curvature-perturbation sweep.
- `ansatz_diagnostics.png`: harmonic-correction residuals and curvature
  sensitivity.

The evaluator passes Ruff and all three Pytest tests. No external data or added
dependencies were required. The only practical difficulty was separating
optimizer-scale effects from the underlying exact identity; comparing raw,
normalized, and staged formulations resolved that issue. There are no open
mathematical questions for the stated Dirichlet problem.

<review score="1.0">
**Scoring convention.** The problem statement supplies no numerical scoring
rule or score range. I therefore use a normalized exact-correctness component:
mathematical correctness and satisfaction of all stated constraints =
1.0/1.0. Component sum = final score = **1.0/1.0**.

**Independent mathematical check.** For
\(u(x)=\tfrac12\sum_{i=1}^{20}x_i^2\), each diagonal second derivative is
exactly 1, hence \(-\Delta u=-20=-d\) throughout \(\Omega\). Moreover,
\(u(x)=g(x)\) identically for every \(x\), and therefore on every face, edge,
and corner of the boundary. The polynomial has the required
\(C^2(\Omega)\cap C(\overline\Omega)\) regularity. The maximum-principle
uniqueness argument is valid: the difference of any two solutions is harmonic,
continuous on the closed bounded domain, and zero on its boundary.

**Dimensions and parameters.** No dimensional inconsistency is present: if
the coordinates carry length units, \(u\) and \(g\) carry length squared and
the Laplacian is dimensionless, matching \(-d\); normalized dimensionless
coordinates are also consistent. The final expression has no fitted free
parameter. In particular, the factor \(1/2\) is fixed exactly by the stated
PDE because \(\Delta(a\sum_i x_i^2)=2ad\), and is independently fixed by the
given boundary datum; it is not a hidden data-selected coefficient.

**Artifact audit.** I reran the evaluator in an isolated temporary directory.
The three regenerated CSV files were byte-for-byte identical to the saved
files, including zero residuals for the final ansatz and the stated
\(|\delta|=10^{-3}\) sensitivity values (PDE maximum 0.04 and sampled boundary
RMSE \(7.4570457007\times10^{-3}\)). All three Pytest tests passed, and Ruff
reported no issues. The diagnostic plot agrees with the CSV outputs.

**Evidence caveat.** The final numerical boundary prediction calls the same
`target` function used as its reference, and the interior assertion compares
that expression with itself; those checks are tautological rather than
independent validation. Likewise, the exactly zero affine-fit right-hand side
is constructed by subtracting two identical floating-point expressions. These
facts weaken the empirical evidence but do not reduce the score, because the
short analytic calculation above proves the PDE, boundary condition, and
regularity exactly. No unsupported performance claim, leakage affecting the
result, systematic error, or constraint violation was found.
</review>
