# Symbolic Solution Recovery on High-Dimensional PDE Benchmarks with AutoSR

Research code and archived results for the manuscript by Jianda Du, Youran Sun, and Haizhao Yang. AutoSR proposes explicit formulas for solutions of partial differential equations (PDEs). This repository pairs the formulas with the problems that produced them and the calculations used to check them.

## Follow one result

For the first excited state of the one-dimensional periodic double well, AutoSR returned three expressions. Two use short sine series. The third uses a Mathieu function. Start with the [problem statement](periodic/candidates/H04_doublewell_1d_eigen2/problem.md), then compare [candidate 0001](periodic/candidates/H04_doublewell_1d_eigen2/0001/ansatz.md), [candidate 0002](periodic/candidates/H04_doublewell_1d_eigen2/0002/ansatz.md), and [candidate 0003](periodic/candidates/H04_doublewell_1d_eigen2/0003/ansatz.md). The manuscript features 0002 because its special-function form represents the exact mode. The [numerical checks of the finite expansions](periodic/results/alternatives/approximate_main_expressions.json) show the errors in the two sine-series approximations.

## Browse the benchmarks

| Collection | Contents | Where to start |
| --- | --- | --- |
| FEX-derived PDEs | 24 distinct instances in 27 archived projects, including variants of the same problem. Each project includes the input and two candidate reports. | [Case inventory and adaptation notes](fex/inventory.csv) · [Candidate folders](fex/cases) |
| Periodic eigenvalue problems | Ten problems covering Fokker–Planck, linear and nonlinear Schrödinger, and double-well operators. All three saved candidates are available for each problem. | [Inputs](periodic/inputs) · [Candidate folders](periodic/candidates) · [Selected candidate IDs and errors](periodic/results/selected/summary.json) |

Each numbered candidate folder contains an `ansatz.md` report and the available supporting calculations. The four core FEX results use report 0002 for [20D Poisson](fex/cases/A01_poisson_20d/0002/ansatz.md), [50D Poisson](fex/cases/A01_poisson_50d/0002/ansatz.md), [29D transport](fex/cases/A02_transport_29d/0002/ansatz.md), and the [24D nonlinear Schrödinger numerical-mass variant](fex/cases/A03_schrodinger_24d_different/0002/ansatz.md).

For the periodic suite, the manuscript presents one representative per problem after checking the candidates against the equation and reference solution. Exact forms take precedence over truncated approximations. Candidate IDs identify saved reports and do not encode a ranking. The [comparison table](periodic/results/comparison/comparison.csv) gives the direct reference error, PDE residual, eigenvalue error, and available published baseline measurements. The direct reference RMS measures pointwise function differences after aligning the arbitrary eigenfunction sign. The baseline and final-expression evaluations use different normalization and sampling procedures.

## Reproduce the checks

Run the following from the repository root with Python 3.12. The requirements pin the numerical packages used to check this release.

```sh
python3 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
python fex/verify_core_expressions.py
python periodic/evaluation/evaluate_selected_best.py
python periodic/evaluation/verify_parallel_approximations.py
python periodic/evaluation/plot_paper_vs_autosr.py
```

On Windows, activate the environment with `.venv\Scripts\activate` in Command Prompt. The FEX check differentiates the four core expressions symbolically. The archived 24D report supplies the separate mass quadrature. The periodic checks evaluate transcriptions of the saved formulas, including five finite approximations, and use 100,000 points for the large-sample errors. The comparison script reads the output of the selected-candidate check.

New outputs appear under `fex/generated/` and `periodic/generated/`. To repeat the selected-candidate check, move the previous `periodic/generated/selected/` directory aside first. Compare the new outputs with the archived [symbolic checks](fex/results/core_identity_checks.json) and [periodic metrics](periodic/results/selected/metrics.csv). These commands reproduce the verification stage. Running the original AutoSR searches requires the separate AutoSR system.
