# Find the Structure, Solve the PDE: Autonomous Reasoning in High Dimensions

Research code and archived results for the manuscript by Jianda Du, Youran Sun, and Haizhao Yang. In the manuscript, LLM agents derive the structure of a solution of a partial differential equation (PDE) from the equation and its prescribed conditions, and record the argument together with the resulting candidate. The agents are run with AutoSR. This repository pairs each candidate and its argument with the problem statement that produced it and the calculations used to check it. The 34 problem statements are drawn from an extended version of HardNumerics, a collection of PDE problems that we compiled during our work on AutoNumerics.

## Follow one result

For the first excited state of the one-dimensional periodic double well, the run produced three candidates. Two use short sine series. The third uses a Mathieu function. Start with the [problem statement](periodic/candidates/H04_doublewell_1d_eigen2/problem.md), then compare [candidate 0001](periodic/candidates/H04_doublewell_1d_eigen2/0001/ansatz.md), [candidate 0002](periodic/candidates/H04_doublewell_1d_eigen2/0002/ansatz.md), and [candidate 0003](periodic/candidates/H04_doublewell_1d_eigen2/0003/ansatz.md). The manuscript features 0002 because its special-function form represents the exact mode. The [numerical checks of the finite expansions](periodic/results/alternatives/approximate_main_expressions.json) show the errors in the two sine-series approximations.

## Browse the benchmarks

| Collection | Contents | Where to start |
| --- | --- | --- |
| Non-periodic problems | 24 distinct instances in 27 archived projects, including variants of the same problem. Each project includes the input and two candidate reports. | [Case inventory and adaptation notes](nonperiodic/inventory.csv) · [Candidate folders](nonperiodic/cases) |
| Periodic eigenvalue problems | Ten problems covering Fokker–Planck, linear and nonlinear Schrödinger, and double-well operators. All three saved candidates are available for each problem. | [Inputs](periodic/inputs) · [Candidate folders](periodic/candidates) · [Selected candidate IDs and errors](periodic/results/selected/summary.json) |

Each numbered candidate folder contains an `ansatz.md` report and the available supporting calculations. For all 24 non-periodic problems the manuscript reports candidate 0002; the two candidates of a problem were run in parallel, so the numbering reflects only the order in which they were created. The four core problems are [20D Poisson](nonperiodic/cases/A01_poisson_20d/0002/ansatz.md), [50D Poisson](nonperiodic/cases/A01_poisson_50d/0002/ansatz.md), [29D transport](nonperiodic/cases/A02_transport_29d/0002/ansatz.md), and the [24D cubic Schrödinger numerical-mass variant](nonperiodic/cases/A03_schrodinger_24d_different/0002/ansatz.md).

For the periodic suite, the manuscript presents one representative per problem after checking the candidates against the equation and reference solution. Exact forms take precedence over truncated approximations. Candidate IDs identify saved reports and do not encode a ranking. The [comparison table](periodic/results/comparison/comparison.csv) gives the direct reference error, PDE residual, eigenvalue error, and available published baseline measurements. The direct reference RMS measures pointwise function differences after aligning the arbitrary eigenfunction sign. The baseline and final-expression evaluations use different normalization and sampling procedures.

## Reproduce the checks

Run the following from the repository root with Python 3.12. The requirements pin the numerical packages used to check this release.

```sh
python3 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
python nonperiodic/verify_core_expressions.py
python periodic/evaluation/evaluate_selected_best.py
python periodic/evaluation/verify_parallel_approximations.py
python periodic/evaluation/plot_paper_vs_autosr.py
```

On Windows, activate the environment with `.venv\Scripts\activate` in Command Prompt. The first check differentiates the four core expressions symbolically. The archived 24D report supplies the separate mass quadrature. The periodic checks evaluate transcriptions of the saved formulas, including five finite approximations, and use 100,000 points for the large-sample errors. The comparison script reads the output of the selected-candidate check.

New outputs appear under `nonperiodic/generated/` and `periodic/generated/`. To repeat the selected-candidate check, move the previous `periodic/generated/selected/` directory aside first. Compare the new outputs with the archived [symbolic checks](nonperiodic/results/core_identity_checks.json) and [periodic metrics](periodic/results/selected/metrics.csv). These commands reproduce the verification stage. Running the original AutoSR searches requires the separate AutoSR system.

## License

The code is released under the [MIT License](LICENSE). The problem statements, candidate reports, archived results, tables, and figures are released under [CC BY 4.0](LICENSE-DATA.md).
