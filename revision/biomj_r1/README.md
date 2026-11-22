# Programs and data for the revised manuscript

"Moment-based efficient estimation and model building for fractional polynomial
regression with skewed errors" (Biometrical Journal, manuscript 2393115, first revision).

Every table, the figure and every number quoted in the text of the manuscript and of
its supplement is written by the scripts listed here. Nothing is typed by hand. The
programs, the data and the stored output are also in the public repository
https://github.com/SZabolotnii/Ku-PMM-FP-code-supplement (tag `r1`).

## Contents

| Path | What it holds |
|---|---|
| `R/r1/` | The estimator (`pmm2_core.R`), model building (`mfp_pmm.R`), the variance-model fit used in the two exploratory screenings (`pmm2_ls.R`), the four simulation studies (`sim_a1_efficiency.R`, `sim_a5_heteroscedastic.R`, `sim_a3_multivariable.R`, `sim_a4_glm.R`), the real-data analyses (`real_data.R`, `data_screen.R`, `pilot_variance.R`, `pilot_variance2.R`), summaries (`summarise.R`), tables (`make_paper_tables.R`) and Figure 1 (`fig_diagnostics.R`) |
| `revision/biomj_r1/PROTOCOL.md` | Aims, data-generating mechanisms, estimands, methods and performance measures of the simulation studies, the screening rule for the real data, and the amendments made after the first complete run |
| `revision/biomj_r1/SPEC_variance_function.md` | The two rules of the exploratory variance-model screenings, each written before its fits |
| `revision/biomj_r1/checks/` | Checks of single statements; their output is in `results/r1/checks/` |
| `revision/biomj_r1/run_all_r1.sh` | Runs everything from scratch |
| `revision/biomj_r1/make_outputs_r1.sh` | Rebuilds every summary, table, number and the figure from the stored replicates |
| `data/r1/` | The Abalone and the PSA data, with sources and checksums in `SOURCE.md` |
| `results/r1/` | Stored output: one row per replicate (`reps.csv.gz`), summaries with Monte Carlo standard errors (`summary.csv`), mixed-model comparisons (`mixed_model.txt`), run records (`run_info.txt`), the screenings and the checks |
| `paper/biomj/`, `paper/figs/`, `refs/` | LaTeX sources of the manuscript and of the supplement; the generated tables are `tab_r1_*.tex`, `stab_r1_*.tex` and `numbers_r1.tex` |

## Software

R 4.5.3 with packages `mfp` 1.5.5.1, `MASS` 7.3.65, `nlme` 3.1.168 and `survival` 3.8.6,
and the base packages `stats`, `splines` and `parallel`. The stored results were obtained
under macOS on an Apple M-series machine (aarch64) with OpenBLAS 0.3.33; the complete
record is `results/r1/session_info.txt`. The scripts use no compiled code of their own.

One check, `checks/core_vs_estempmm.R`, compares the estimator with the package
`EstemPMM` 0.5.0 (https://github.com/SZabolotnii/EstemPMM). It is skipped when the
package is not installed, and no result of the manuscript depends on it.

## How to reproduce

All commands are run from the top directory of the archive.

**From the stored replicates (about twenty minutes on one core).**

```sh
sh revision/biomj_r1/make_outputs_r1.sh
```

The replicates of Study 1 are not in the archive, to keep it below the portal's file-size
limit; the script recomputes them first from their seeds (about twelve minutes on one
core, 1.5 minutes with `PMMFP_CORES=8`), and they are identical to the ones the paper
used. It then recomputes the summaries from `results/r1/*/reps.csv.gz`, repeats the real-data
screening, the two variance-model screenings and the checks, and writes the tables,
the numbers quoted in the text and Figure 1. The manuscript and the supplement are
then built in `paper/biomj/` with

```sh
xelatex main && bibtex main && xelatex main && xelatex main
pdflatex supplementary && bibtex supplementary && pdflatex supplementary && pdflatex supplementary
```

**From scratch (about five and a half hours on 8 cores).**

```sh
sh revision/biomj_r1/run_all_r1.sh 8
```

This runs the seven simulation runs and then `make_outputs_r1.sh`. The argument is the
number of cores. Every replicate has its own seed, `seed0 + 100000 * setting + replicate`,
with `seed0` fixed in each simulation script and recorded in `run_info.txt`, so the
replicates do not depend on the number of cores or on the order in which they are
computed. Parallel computation uses forking (`parallel::mclapply`), which is not
available under Windows; there the number of cores has to be given as 1.

| Run | Replicates per setting | Settings | Time on 8 cores |
|---|---|---|---|
| Study 1, `a1` | 10000 | 30 | 1.5 min |
| Study 2, `a5` | 5000 | 16 | 0.5 min |
| Study 3, `a3_p10` (10 covariates) | 1000 | 18 | 55 min |
| Study 3, `a3_p20` (20 covariates) | 500 | 18 | 82 min |
| Study 3, `a3_p50` (50 covariates) | 200 | 18 | 107 min |
| Study 4, fixed model, `a4_fixed` | 5000 | 9 | 0.5 min |
| Study 4, model building, `a4_select` | 1000 | 9 | 92 min |

A single replicate can be recomputed from its seed; `checks/a3_failed_replicates.R`
does this for the replicates of Study 3 that were dropped because `mfp` did not converge.

## Where each result comes from

| In the manuscript | Script | Stored result |
|---|---|---|
| Table 1, Table S1 (Study 1) | `sim_a1_efficiency.R`, `summarise.R a1` | `results/r1/a1/summary.csv` |
| Table 2, Table S2 (Study 2) | `sim_a5_heteroscedastic.R`, `summarise.R a5` | `results/r1/a5/summary.csv` |
| Table 3, Tables S3 and S4, numbers of Section 3.3 (Study 3) | `sim_a3_multivariable.R`, `summarise.R a3` | `results/r1/a3_summary.csv`, `results/r1/a3_mixed_model.txt` |
| Table 4, numbers of Section 3.4 (Study 4) | `sim_a4_glm.R`, `summarise.R a4_fixed`, `summarise.R a4_select` | `results/r1/a4_fixed/summary.csv`, `results/r1/a4_select/summary.csv`, `results/r1/a4_select/mixed_model.txt` |
| Table 5, left block, and Section 4.2 | `data_screen.R` | `results/r1/data_screen/screen.csv`, `coefficients.csv` |
| Table 5, middle block, and Section 4.3 | `pilot_variance.R`, `checks/pilot_bodyfat_sensitivity.R` | `results/r1/pilot_variance/` |
| Table 5, right block, and Section 4.3 | `pilot_variance2.R`, `checks/pilot2_abalone_undefined.R` | `results/r1/pilot_variance2/` |
| Figure 1 | `fig_diagnostics.R` | `paper/figs/fig_r1_diagnostics.pdf` |
| Section 4.4 (the two examples of the first version) | `checks/submitted_examples_variance.R` | `results/r1/checks/submitted_examples_variance.txt` |
| Supplement, Section S4 (checks of the variance formulas) | `checks/t2_variance_check.R`, `checks/t2prime_variance_check.R` | `results/r1/checks/t2_variance_check.txt`, `t2prime_variance_check.txt` |
| Fitted mean at the design centre gains nothing (Corollary 2) | `checks/intercept_check.R` | `results/r1/checks/intercept_check.txt` |

The tables are written by `make_paper_tables.R` from the stored results in the third
column, and the numbers quoted in Sections 3.3 and 3.4 are the macros of
`paper/biomj/numbers_r1.tex`.

## Data

| Data set | Where it comes from |
|---|---|
| Abalone | `data/r1/abalone/abalone.data`, UCI Machine Learning Repository, DOI 10.24432/C55C7W, licence CC BY 4.0 |
| Prostate-specific antigen | `data/r1/prostate/prostate.data`, Stamey et al. (1989) as distributed with Hastie, Tibshirani and Friedman, *The Elements of Statistical Learning* |
| Body fat | `mfp::bodyfat` (Johnson 1996) |
| Boston housing | `MASS::Boston` (Harrison and Rubinfeld 1978) |
| German Breast Cancer Study Group, primary biliary cirrhosis (Section 4.4 only) | `mfp::GBSG`, `survival::pbc` |

Checksums of the two stored files are in `data/r1/SOURCE.md`.
