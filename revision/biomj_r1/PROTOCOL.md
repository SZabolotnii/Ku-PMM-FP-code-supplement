# Simulation and data-analysis protocol, revision R1 (Biometrical Journal 2393115)

Written 2026-11-19, before the reported runs. Structure follows the ADEMP scheme
(aims, data-generating mechanisms, estimands, methods, performance measures).
Each study is one script in `R/r1/`; every script stores replicate-level output
(`results/r1/<study>/reps.csv.gz`) and its run information (`run_info.txt`).
The seed of replicate `r` in cell `c` is `seed0 + 100000 * c + r`, so a single
replicate can be regenerated alone.

What preceded this protocol, for the record:

- `revision/biomj_r1/checks/intercept_check.R` (2026-11-19): the check that
  showed the variance reduction holds for slopes only.
- A feasibility pilot of study A3 (seed 777; cells: Normal, Gamma(3),
  Exponential; n = 150, 300; p = 10, 50), started to measure run time. It was
  stopped after 40 minutes without writing any output, so no pilot result
  exists; single replicates timed separately took 1 to 40 seconds. Smoke runs
  of 3 to 250 replicates of A1, A4 and A5 checked that the scripts run.
- A look at the four candidate data sets with the standard MFP fit and
  least-squares residual diagnostics only (no PMM2 fit), which is what the
  screening rule of section B uses.

## Common elements

**Estimator.** PMM2 as in `R/r1/pmm2_core.R`: moments from the least-squares
residuals of the model being fitted, Newton iterations from the least-squares
fit; when the equation has no root within reach (no convergence in 50
iterations), the one-step estimator is used and the replicate is flagged.
Standard errors from Corollary S4 of the supplement.

**Error laws** (mean 0, variance 1): Normal, Laplace, Beta(2,5), Gamma(3),
Exponential, Log-normal(0.5). Theoretical g2: 1, 1, 0.811, 0.667, 0.500, 0.612.

**Monte Carlo error.** Every reported proportion and mean comes with its Monte
Carlo standard error; variance ratios with a bootstrap standard error over
replicates (500 resamples).

## A1. Efficiency and inference on a known model — `sim_a1_efficiency.R`

- **Aim.** Variance of slopes, intercept and fitted means under PMM2 relative
  to least squares; coverage of 95% intervals; equivalence of the one-step and
  the iterated estimator.
- **Data.** y = 1 + 0.8/x + 0.6 log x + xi, x ~ U(0.2, 4): an FP2 model with
  powers (-1, 0). n = 50, 100, 200, 500, 1000; six error laws.
- **Estimands.** Both slopes, the intercept, the fitted mean at x = 2 and at
  the population mean of the regressors.
- **Methods.** LS; PMM2 iterated; PMM2 one step.
- **Measures.** Bias; variance ratio to LS; coverage with the covariance of
  Corollary S4 and with the submitted formula g2 s^2 (X'X)^-1; share of data
  sets without a root.
- **Replicates.** 10 000 per cell (Monte Carlo SE of a coverage near 0.95: 0.002).

## A3. Multivariable model building — `sim_a3_multivariable.R`

- **Aim.** Selection of covariates and of FP functions, and error of the fitted
  mean, for MFP with and without the PMM2 score.
- **Data.** p = 10, 20, 50 covariates from a Gaussian copula with AR(1)
  correlation 0.5; every fifth covariate binary, the others uniform on
  [0.2, 4]. Five active covariates whatever p: 0.42 log x1 (FP1, power 0),
  0.28/x3 (FP1, power -1), 0.40 x5 (binary), 0.18 x6 (linear),
  0.90 x8 - 0.225 x8^2 (FP2, powers 1 and 2). Additive error, variance 1, six
  laws. n = 150, 300, 600. The effect sizes were set from a power calculation
  for the standard MFP tests at n = 300 (per-term standard deviation of the
  effect between 0.2 and 0.3), before any run.
- **Estimands.** The active set; the FP powers of each active covariate; the
  mean function at the observed covariate values.
- **Methods.** MFP: R package `mfp`, Gaussian, `select = alpha = 0.05`, FP2
  allowed for every continuous covariate. MFP+PMM: the same selected model,
  PMM2 coefficients. PMM-MFP: MFP on the pseudo-response, the pseudo-response
  recomputed from the selected model, at most four rounds, PMM2 coefficients on
  the final model.
- **Measures.** Covariate level: power (share of active covariates selected),
  FDR (share of selected covariates that are inactive), F1. Function level: the
  same three, counting a selected covariate as a true discovery only if its
  powers equal the true ones. Probability that the whole model is exactly
  right. Mean squared error of the fitted mean. Rounds, stability, run time.
- **Replicates.** 1000 per cell for p = 10, 500 for p = 20 and 200 for
  p = 50, because one replicate takes up to 40 seconds at p = 50 (Monte Carlo
  SE of a proportion near 0.5: 0.016, 0.022 and 0.035). The three methods are
  applied to the same data sets, so differences between methods are estimated
  more precisely than these figures suggest.
- **Formal comparison.** Linear mixed model for each measure with method as
  fixed effect (PMM-MFP as reference) and random intercepts for setting
  (law x n x p) and for data set within setting (the three methods see the
  same data).

## A4. Price against a correctly specified parametric fit — `sim_a4_glm.R`

- **Aim.** Loss of the moment-based fit when a parametric model is right.
- **Data.** Covariates and linear predictor as in A3 with p = 10;
  y = exp{eta(x)} eps with E eps = 1 and eps ~ Gamma(shape 3), Exponential, or
  log-normal (sd 0.5 on the log scale). n = 150, 300, 600. On the log scale
  these are location-shift models with skewed errors for the first two.
- **Estimands.** Slopes of eta on the true model (part "fixed"); active set
  and FP powers (part "select").
- **Methods.** Fixed: ML under the true family (Gamma GLM with log link;
  Gaussian model for log y in the log-normal case), LS on log y, PMM2 on log y.
  Select: MFP with the Gamma family and log link; MFP, MFP+PMM and PMM-MFP on
  log y.
- **Measures.** Fixed: variance of each slope as a ratio to ML. Select: as A3,
  with the error of the fitted linear predictor after removing its mean level.
- **Replicates.** 5000 (fixed), 1000 (select).
- **Scope note.** A Beta family is not included: a response with a Beta law has
  a variance tied to its mean, so no additive location-shift representation
  exists on a fixed scale and the estimator's assumption fails (study A5 shows
  what that costs). Additive Exponential and Beta(2,5) errors have a support
  that moves with the regression function, so their location-model likelihood
  is non-regular; they are covered by A1 and A3 without a likelihood reference.

## A5. Error variance depending on a covariate — `sim_a5_heteroscedastic.R`

- **Aim.** Behaviour of PMM2 when the location-shift assumption fails, and
  power of the studentised Breusch-Pagan (Koenker) test to detect it.
- **Data.** Model of A1 with error s(x) xi, s(x) = exp{lambda (log x - E log x)},
  lambda = 0, 0.1, 0.2, 0.4; Gamma(3) and Normal xi; n = 200, 1000.
- **Estimand.** Coefficient of log x.
- **Measures.** Bias, standard deviation, RMSE, coverage, rejection rate of the
  Koenker test at 5%.
- **Replicates.** 5000.

## B. Real data: screening rule — `data_screen.R`

Candidate data sets, fixed in the response plan of 2026-11-19 before any fit:
Abalone (UCI), Boston housing (`MASS::Boston`), body fat (`mfp::bodyfat`),
prostate-specific antigen (Stamey et al. 1989). Responses: rings; median value
(tracts top-coded at 50 excluded, because top-coding is censoring; the variable
built on racial composition is not used); percent body fat (Siri); PSA. Each
response is analysed on the natural, square-root and log scale.

For each data set and scale the standard MFP model is fitted
(`select = alpha = 0.05`). The analysis qualifies for the PMM2 fit if all three
hold; all are computed from the least-squares fit alone:

1. MFP selects a nonlinear function for at least one covariate;
2. the residual skewness is material: estimated g2 below 0.9;
3. the Koenker test on the selected regressors does not reject at 5%, so the
   location-shift assumption is not contradicted.

Every data set and scale is reported with these three quantities, whether or
not it qualifies. For each analysis, qualified or not, the paper also reports
the PMM2 fit and the size of its difference from least squares in units of the
standard error that the difference has under the assumption,
sqrt(1 - g2) times the least-squares standard error.

## Amendments after the first complete run (2026-11-19)

All were made after the results of the first run had been seen, and are
reported as such.

1. **A4, select: a second Gamma comparator.** In the first run the Gamma MFP
   selected inactive covariates in 0.1% to 0.4% of cases under the Gamma(3) and
   log-normal laws and had about half the power of the other methods at
   n = 150. The cause is in the software, not in the model: for a non-Gaussian
   family `mfp` 1.5.5.1 refers deviance differences to chi-squared with the
   dispersion fixed at 1 (`fp.fit`: `dispersion <- if (gauss) ... else 1`). That
   is right for the Exponential law and conservative when the dispersion is
   below 1 (1/3 and 0.28 here). The first run is kept as "GLM-MFP (Gamma, log
   link)", which is what a user of the package gets. A second comparator,
   "GLM-MFP (scaled deviance)", divides the deviance by a Pearson estimate of
   the dispersion from a Gamma GLM with a natural cubic spline (3 df) for every
   continuous covariate. It is the quasi-likelihood analysis and is valid under
   all three laws, since the variance is proportional to the squared mean in
   each. Study A4 "select" was rerun with the same seeds on 2026-11-20 (a
   rerun started the day before was stopped unfinished and wrote nothing);
   the four methods of the first run reproduce their first-run summaries
   exactly, and `results/r1/a4_select/` now holds five methods.
2. **A3: which call stopped in a dropped replicate.** In the first run a
   replicate was dropped for all methods when any call of `mfp` stopped with
   "No convergence within 20 iterations".
   `revision/biomj_r1/checks/a3_failed_replicates.R` regenerates each
   replicate dropped in that run from its seed and records whether the
   standard MFP fit or a round of PMM-MFP stopped. For the first run the
   answer was 79 times the standard fit and 137 times a round of PMM-MFP
   (the table is in the history of the repository, commit `9847ff4`).
   `results/r1/a3_failed_replicates.csv` now holds the same check for the
   rerun of amendment 3.
3. **PMM-MFP when a selection round does not converge (2026-11-20).** In the
   first run 137 of the 216 replicates dropped in A3, and 17 of 25 in A4
   "select", stopped inside a round of PMM-MFP, not in the standard MFP fit, so
   dropping them could favour PMM-MFP (in A3 by less than 0.005 in power in
   any cell). The procedure now states what it does: if the backfitting of
   `mfp` does not converge in a round, the model of the previous round is kept
   and the fit is flagged (`mfp_stopped`). A replicate is dropped for all
   methods only when the standard MFP fit itself stops. A3 and A4 "select"
   were rerun with the same seeds (the corresponding steps of
   `revision/biomj_r1/run_all_r1.sh`);
   the results reported in the paper are those of the rerun. In the rerun 79
   of the 30 600 replicates of A3 are dropped (35, 20 and 24 for p = 10, 20
   and 50), all of them because the standard MFP fit stopped, and 8 of the
   9000 of A4 "select". A round of PMM-MFP stopped in at most 3.0% of the data
   sets of a setting in A3 and 0.7% in A4. Against the first run no setting
   mean of MFP or PMM-MFP moved by more than 0.003 in power or 0.005 in FDR in
   A3, and none by more than 0.002 in A4.
