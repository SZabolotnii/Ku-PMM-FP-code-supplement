# Programs and data for the revised manuscript

"Moment-based efficient estimation and model building for fractional polynomial
regression with skewed errors" (Biometrical Journal, manuscript 2393115, first revision).

Every table, the figure and every number quoted in the text of the manuscript and of
its supplement is written by the scripts listed here. Nothing is typed by hand. The
programs, the data and the stored output are also in the public repository
https://github.com/SZabolotnii/Ku-PMM-FP-code-supplement (release `v1.1.0`),
archived at Zenodo, https://doi.org/10.5281/zenodo.25038547.

## Contents

| Path | What it holds |
|---|---|
| `R/r1/` | The estimator (`pmm2_core.R`), model building (`mfp_pmm.R`), the variance-model fit used in the two exploratory screenings (`pmm2_ls.R`), the four simulation studies (`sim_a1_efficiency.R`, `sim_a5_heteroscedastic.R`, `sim_a3_multivariable.R`, `sim_a4_glm.R`), the real-data analyses (`real_data.R`, `data_screen.R`, `pilot_variance.R`, `pilot_variance2.R`), summaries (`summarise.R`), tables (`make_paper_tables.R`, `export_tables.R`), Figure 1 (`fig_diagnostics.R`), the spot check (`spot_check.R`), the comparison with other seeds (`seed_check.R`) and the software record (`session_record.R`) |
| `revision/biomj_r1/PROTOCOL.md` | Aims, data-generating mechanisms, estimands, methods and performance measures of the simulation studies, the screening rule for the real data, and the amendments made after the first complete run |
| `revision/biomj_r1/SPEC_variance_function.md` | The two rules of the exploratory variance-model screenings, each written before its fits |
| `revision/biomj_r1/checks/` | Checks of single statements; their output is in `results/r1/checks/` |
| `revision/biomj_r1/run_all_r1.sh` | Runs everything from scratch |
| `revision/biomj_r1/make_outputs_r1.sh` | Rebuilds every summary, table, number and the figure from the stored replicates |
| `revision/biomj_r1/run_seed_check.sh` | Repeats the simulation studies with other seeds |
| `data/r1/` | The Abalone and the PSA data; sources, terms, checksums and variables in `SOURCE.md` |
| `results/r1/tables/`, `results/r1/figures/` | Tables 1 to 5 and S1 to S5 as CSV files and Figure 1, under their numbers in the paper |
| `results/r1/` | Stored output: one row per replicate (`reps.csv.gz`), summaries with Monte Carlo standard errors (`summary.csv`), mixed-model comparisons (`mixed_model.txt`), run records (`run_info.txt`), the screenings, the checks, and the repetition with other seeds (`seed_check/`) |
| `paper/biomj/`, `paper/figs/`, `refs/` | LaTeX sources of the manuscript and of the supplement; the generated tables are `tab_r1_*.tex`, `stab_r1_*.tex` and `numbers_r1.tex` |

## Software

R 4.5.3 with packages `mfp` 1.5.5.1, `MASS` 7.3.65, `nlme` 3.1.168 and `survival` 3.8.6,
and the base packages `stats`, `splines` and `parallel`. The stored results were obtained
under macOS on an Apple M-series machine (aarch64) with OpenBLAS 0.3.33; the output of
`sessionInfo()` with all packages loaded is in `results/r1/session_info.txt` and at the end
of this file. The scripts use no compiled code of their own. The tables and the numbers in
the text were reproduced identically on a second computer with R 4.6.2, `nlme` 3.1.171,
`MASS` 7.3.66 and `survival` 3.8.12.

One check, `checks/core_vs_estempmm.R`, compares the estimator with the package
`EstemPMM` 0.5.0 (https://github.com/SZabolotnii/EstemPMM, release tag `v0.5.0`; install
with `remotes::install_github("SZabolotnii/EstemPMM@v0.5.0")`). It is skipped when the
package is not installed, and no result of the manuscript depends on it.

## How to reproduce

All commands are run from the top directory of the archive. No script has to be edited.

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

**Spot check (about 80 seconds on 8 cores).** Recomputes the first two replicates of every
setting of every run from their seeds and compares them with the stored ones (Study 1, whose
replicates are not in the archive, is checked after `make_outputs_r1.sh` has recomputed them):

```sh
PMMFP_CORES=8 Rscript --vanilla R/r1/spot_check.R
```

Arguments change the number of replicates and the runs, for example
`R/r1/spot_check.R 10 a3_p10 a4_select`. The other studies' scripts can be shortened in the
same way: their first arguments are the number of replicates and the output directory.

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

**Number of cores.** Only the simulation studies run in parallel, in `run_cells()` of
`R/r1/sim_common.R`. The number of cores is the argument of `run_all_r1.sh` and
`run_seed_check.sh`, or the environment variable `PMMFP_CORES` for the other scripts;
`make_outputs_r1.sh` uses one core unless it is set. The results do not depend on it.

**Hardware.** A laptop (MacBook Air, Apple M5, 10 cores, 16 GB memory).

| Run | Replicates per setting | Settings | Time on 8 cores |
|---|---|---|---|
| Study 1, `a1` | 10000 | 30 | 1.5 min |
| Study 2, `a5` | 5000 | 16 | 0.5 min |
| Study 3, `a3_p10` (10 covariates) | 1000 | 18 | 55 min |
| Study 3, `a3_p20` (20 covariates) | 500 | 18 | 82 min |
| Study 3, `a3_p50` (50 covariates) | 200 | 18 | 107 min |
| Study 4, fixed model, `a4_fixed` | 5000 | 9 | 0.5 min |
| Study 4, model building, `a4_select` | 1000 | 9 | 92 min |

**Other seeds (about 50 minutes on 7 cores).** `sh revision/biomj_r1/run_seed_check.sh 8`
repeats Studies 1 and 2 and the fixed-model part of Study 4 in full, and the model-building
studies with a fifth of the replicates, with seeds that the paper does not use. The
comparison with the paper is in `results/r1/seed_check/seed_check.txt`; the replicates of
this repetition are not stored. In every setting in which two methods are separated by more
than three standard errors in the paper, their order is the same in the repetition.

A single replicate can be recomputed from its seed; `checks/a3_failed_replicates.R`
does this for the replicates of Study 3 that were dropped because `mfp` did not converge.

## Where each result comes from

| In the manuscript | Script | Stored result |
|---|---|---|
| Table 1, Table S1 (Study 1) | `sim_a1_efficiency.R`, `summarise.R a1` | `results/r1/a1/summary.csv` |
| Table 2, Table S2 (Study 2) | `sim_a5_heteroscedastic.R`, `summarise.R a5` | `results/r1/a5/summary.csv` |
| Table 3, Tables S3 to S5, numbers of Section 3.3 (Study 3) | `sim_a3_multivariable.R`, `summarise.R a3` | `results/r1/a3_summary.csv`, `results/r1/a3_mixed_model.txt` |
| Table 4, numbers of Section 3.4 (Study 4) | `sim_a4_glm.R`, `summarise.R a4_fixed`, `summarise.R a4_select` | `results/r1/a4_fixed/summary.csv`, `results/r1/a4_select/summary.csv`, `results/r1/a4_select/mixed_model.txt` |
| Table 5, left block, and Section 4.2 | `data_screen.R` | `results/r1/data_screen/screen.csv`, `coefficients.csv` |
| Table 5, middle block, and Section 4.3 | `pilot_variance.R`, `checks/pilot_bodyfat_sensitivity.R` | `results/r1/pilot_variance/` |
| Table 5, right block, and Section 4.3 | `pilot_variance2.R`, `checks/pilot2_abalone_undefined.R` | `results/r1/pilot_variance2/` |
| Figure 1 | `fig_diagnostics.R` | `paper/figs/fig_r1_diagnostics.pdf` |
| Section 4.4 (the two examples of the first version) | `checks/submitted_examples_variance.R` | `results/r1/checks/submitted_examples_variance.txt` |
| Supplement, Section S4 (checks of the variance formulas) | `checks/t2_variance_check.R`, `checks/t2prime_variance_check.R` | `results/r1/checks/t2_variance_check.txt`, `t2prime_variance_check.txt` |
| Fitted mean at the design centre gains nothing (Corollary 2) | `checks/intercept_check.R` | `results/r1/checks/intercept_check.txt` |

The tables are written by `make_paper_tables.R` from the stored results in the third
column; `export_tables.R` saves them as `results/r1/tables/Table_1.csv` to `Table_S5.csv`
with the digits printed in the paper, and Figure 1 as `results/r1/figures/Figure_1.pdf`.
The numbers quoted in Sections 3.3 and 3.4 are the macros of
`paper/biomj/numbers_r1.tex`.

## Data

| Data set | Where it comes from, and terms |
|---|---|
| Abalone | `data/r1/abalone/abalone.data`, UCI Machine Learning Repository, DOI 10.24432/C55C7W, licence CC BY 4.0 |
| Prostate-specific antigen | `data/r1/prostate/prostate.data`, Stamey et al. (1989) as distributed with Hastie, Tibshirani and Friedman, *The Elements of Statistical Learning*, https://hastie.su.domains/ElemStatLearn/; the source page states no licence |
| Body fat | `mfp::bodyfat` (Johnson 1996); package under GPL (>= 2) |
| Boston housing | `MASS::Boston` (Harrison and Rubinfeld 1978); package under GPL-2 or GPL-3 |
| German Breast Cancer Study Group, primary biliary cirrhosis (Section 4.4 only) | `mfp::GBSG`, GPL (>= 2); `survival::pbc`, LGPL (>= 2) |

The variables of all data sets are described in `data/r1/SOURCE.md`, with the checksums of
the two stored files.

## Output of sessionInfo()

```
R version 4.5.3 (2026-03-11)
Platform: aarch64-apple-darwin25.3.0
Running under: macOS 27.2.1

Matrix products: default
BLAS:   /opt/homebrew/Cellar/openblas/0.3.33/lib/libopenblasp-r0.3.33.dylib 
LAPACK: /opt/homebrew/Cellar/r/4.5.3/lib/R/lib/libRlapack.dylib;  LAPACK version 3.12.1

locale:
[1] C.UTF-8/C.UTF-8/C.UTF-8/C/C.UTF-8/C.UTF-8

time zone: Europe/Kyiv
tzcode source: internal

attached base packages:
[1] parallel  splines   stats     graphics  grDevices utils     datasets 
[8] methods   base     

other attached packages:
[1] EstemPMM_0.5.0 nlme_3.1-168   MASS_7.3-65    mfp_1.5.5.1    survival_3.8-6

loaded via a namespace (and not attached):
[1] compiler_4.5.3      Matrix_1.7-4        grid_4.5.3         
[4] numDeriv_2016.8-1.1 lattice_0.22-9
```
