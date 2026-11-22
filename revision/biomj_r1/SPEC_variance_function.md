# Specification — PMM2 for fractional-polynomial models with a variance function

Revision R1 of Biometrical Journal manuscript 2393115. Written 2026-11-19, after
the author chose to extend the method to models in which the error variance
depends on covariates (option 2 of the three in
`AutoSci/wiki/outputs/rebuttal-pmm-fp-biomj-r1.md`, section R7).
Revised manuscript due 2027-02-17.

Status of every formula below: derived by hand while planning. None is proved,
audited or checked numerically yet; phase 1 does that.

## 1. Why

The submitted method assumes a location-shift model: the error variance does
not depend on covariates. The revision work of 2026-11-19 showed three things.

- Under that assumption the method works: slope variance falls by the factor
  g2 (study A1), model selection on the pseudo-response finds more active
  covariates at the same or lower false discovery rate for p = 10, 20, 50
  (study A3), and on the log scale the slope variances are 2–3% above those of
  a correctly specified Gamma GLM under Gamma(3) errors and 12–14% above under
  Exponential errors, against 16–19% and 56–61% for least squares (study A4).
- When the variance depends on a covariate the slopes are biased: the mildest
  dependence studied (lambda = 0.1 in study A5) already cuts the coverage of
  the 95% interval to 0.90 at n = 1000, and lambda = 0.2 cuts it to 0.73.
- No real data set qualifies. Under the screening rule fixed in `PROTOCOL.md`,
  none of 12 analyses (Abalone, Boston, body fat, PSA; three scales each) has
  skewed residuals and a constant variance. The reviewer asked for Abalone and
  Boston by name.

The extension has to make the method valid on such data and keep a gain worth
reporting. Whether it does is not known. Phase 0 tests it on the real data
before any other work is done.

## 2. Model

Independent observations (y_i, z_i), i = 1..n.

    y_i = x_i' beta + sigma_i eps_i,      log sigma_i^2 = w_i' alpha

- x_i: intercept and the FP-transformed covariates of the mean model.
- w_i: intercept and the regressors of the variance model, functions of the
  covariates only.
- eps_i: independent, E eps = 0, E eps^2 = 1, with skewness gamma3 and excess
  kurtosis gamma4 that do not depend on the covariates; finite eighth moment.

The homoscedastic model of the submitted paper is the case w_i = 1.

Not covered: a variance that is a function of the mean (handled, as in study
A4, by analysing a transformed response when the transformation makes the
variance constant); censored responses; dependent observations.

## 3. Estimator

Second-order polynomial maximisation for theta = (beta, alpha) is the optimal
combination of the linear and the quadratic estimating function,

    h1_i = y_i - x_i' beta,      h2_i = h1_i^2 - sigma_i^2,

with Var h1 = sigma^2, Cov(h1, h2) = gamma3 sigma^3,
Var h2 = (gamma4 + 2) sigma^4. Writing r_i = h1_i / sigma_i and
a = gamma3 / (gamma4 + 2), the equations are

    beta:    sum_i (x_i / sigma_i) { r_i - a (r_i^2 - 1) } = 0
    alpha:   sum_i w_i { (r_i^2 - 1) - gamma3 r_i } = 0

gamma3 and gamma4 are replaced by the sample moments of the standardised
residuals of the starting fit.

**Pseudo-response.** One scoring step for beta from a weighted least-squares
start is weighted least squares, with weights 1 / sigma_i^2, of

    y~_i = y_i - a sigma_i (r_i^2 - 1)

on x_i. With sigma_i constant this is the pseudo-response of the present
supplement (Lemma S7).

**Algorithm.**

1. Mean model by least squares; variance model by a Gamma GLM with log link
   for the squared residuals; weighted least-squares refit of the mean; repeat
   once.
2. Standardised residuals, their third and fourth moments, a.
3. One scoring step of the joint equations (beta from the pseudo-response,
   alpha from its own equation), or iteration to the root; the one-step
   estimator is the fallback when no root is found, as now.

## 4. Theory to establish (phase 1)

T1. **Joint asymptotic normality** of (beta^, alpha^) for the one-step and the
    iterated estimator, with the Godambe information

        I_bb = (gamma4+2) X~'X~ / D,   I_ba = -gamma3 X~'W / D,   I_aa = W'W / D,

    X~ the matrix of rows x_i / sigma_i, W the matrix of rows w_i,
    D = gamma4 + 2 - gamma3^2. Estimating gamma3 and gamma4 does not change the
    limit.

T2. **Where the gain is.** Profiling out alpha gives

        Var(beta^) = g2 { X~' (I - (1 - g2) P_W) X~ }^{-1},     g2 = 1 - gamma3^2 / (gamma4 + 2),

    P_W the projection on the columns of W. The factor g2 applies to the part
    of the weighted mean regressors that is orthogonal to the variance
    regressors; the part inside their span keeps the weighted least-squares
    variance. With W = 1 this is Theorem S2 of the present supplement (slopes
    gain, the intercept does not). Consequence to state plainly: the richer the
    variance model, the smaller the gain, and a variance model that spans the
    weighted mean regressors leaves none.

T3. **What consistency needs.** The beta equation has mean zero whenever the
    mean and the variance model are right, whatever the third and fourth
    moments do. A skewness that varies with covariates costs efficiency and
    requires a sandwich covariance; it does not bias beta^. A wrong variance
    model does: the limit of beta^ moves by a multiple of
    Cov{x / sigma, sigma0^2 / sigma^2}, the extension of Remark S6.

T4. **Standard errors.** Model-based from T2, and a sandwich version that
    stays valid when the standardised third and fourth moments are not
    constant.

T5. **Tests for model building.** A deviance test on the pseudo-response is
    chi-squared only for terms orthogonal to the variance regressors, because
    the estimated alpha adds noise to y~ in the directions of W. Selection
    therefore uses Wald tests from the covariance of T2 (T4 as a sensitivity
    analysis). To be checked: whether adding the columns sigma_i w_i to the
    weighted regression as nuisance regressors restores the plain deviance
    test, and what that costs.

T6. **Consistency of selection**, the extension of Theorem S9 (BIC) to the
    weighted pseudo-response.

Each statement gets a numerical refuting check before its proof is written
(script under `revision/biomj_r1/checks/`), then a two-family proof audit.
The astra arm of the audit of the present supplement is still owed (run 4 of
2026-11-19 returned no verdicts: backend quota).

## 5. Model building

- **Mean.** The MFP function selection procedure (closed test, FP2 allowed,
  backfitting), with the tests of T5. `mfp` 1.5.5.1 cannot be used as it is: it
  takes no prior weights, and for non-Gaussian families it fixes the
  dispersion at 1 (PROTOCOL.md, amendment 1). Options, to settle in phase 2:
  `mfp2` if it accepts weights and a user-supplied test, otherwise an own
  implementation of the procedure with a pluggable test, validated against
  `mfp` on Gaussian homoscedastic data (identical selections required).
- **Variance.** Log-linear in the covariates, each entered linearly, reduced by
  backward elimination at 5% (Wald tests in the Gamma GLM for the squared
  standardised residuals). FP functions in the variance model are a possible
  later extension, not part of this revision.
- **Order.** Mean by MFP → variance → pseudo-response → mean by MFP with the
  PMM2 tests → variance again; at most four rounds, as now. If a round does not
  converge, the model of the previous round is kept and the fit is flagged.
  The present `pmm_mfp()` stops instead: 137 of the 216 replicates dropped in
  study A3 stopped in a PMM-MFP round, 79 in the standard MFP fit
  (`results/r1/a3_failed_replicates.csv`). To be fixed in phase 2 for both
  the homoscedastic and the new procedure.

## 6. Diagnostics

1. **Variance model adequate.** Studentised score test of r^2 - 1 against
   regressors outside the variance model: the log of every continuous
   covariate and the fitted mean. A rejection means "do not use PMM2 here".
2. **Shape constant.** The same test for r^3. A rejection means: use the
   sandwich standard errors and expect less than the nominal gain.
3. **Standardised shift.** Difference between the PMM2 and the weighted
   least-squares slopes in units of its standard error under the model; values
   that look like N(0, 1) support the model.
4. **Reported for every fit:** g2 of the standardised residuals and, per
   coefficient, the variance ratio to weighted least squares implied by T2.

## 7. Phases and exit checks

Dates are internal targets; the journal's date is 2027-02-17.

**Phase 0 — real-data pilot. Exit by 2026-11-26. Decides whether the rest is
done.**
Rule B', fixed here before any of these fits is run. Data and scales as in
rule B of `PROTOCOL.md` (12 analyses). For each: MFP mean model as in rule B
(powers kept); variance model as in section 5; algorithm steps 1–2; then

- (a) MFP selects a nonlinear function for at least one covariate;
- (b) diagnostic 1 does not reject at 5%;
- (c) the median over slope coefficients of the T2 variance ratio to weighted
  least squares is at most 0.9.

An analysis qualifies if (a)–(c) hold. All 12 are reported, with g2 before and
after standardisation, the selected variance regressors, diagnostics 1–3 and
the per-coefficient ratios.
*Go:* at least one analysis qualifies on the natural or the log scale.
*No-go:* none does. Then work stops and the author chooses again between the
narrow paper and withdrawal; no further variance models are tried on these
data.
Expected weak point: skewness of raw residuals is partly produced by unequal
variances, so g2 may move toward 1 after standardisation.

**Phase 1 — theory. Exit by 2026-12-10.** T1–T6 in `supp_theory.tex`, each with
its refuting check; proof audit with both arms and no FALSE or GAP verdict left
unanswered.

**Phase 2 — code. Exit by 2026-12-17.** `R/r1/pmm2_ls.R` (joint estimator,
covariances of T2 and T4, diagnostics) and the selection procedure of section
5; unit tests; agreement with `pmm2_core.R` when W = 1 (to 1e-8 of a standard
error); agreement of the selection with `mfp` on Gaussian homoscedastic data.

**Phase 3 — simulations. Exit by 2027-01-07.** Additions to `PROTOCOL.md`,
written before the runs:

- A6: efficiency and coverage under a log-linear variance, by error law and by
  overlap between mean and variance regressors (tests T2 directly);
- A7: selection under a log-linear variance (design of A3, p = 10 and 20);
- A8: misspecified variance model and non-constant skewness (tests T3 and the
  diagnostics);
- comparators: weighted least squares with MFP (variance model, no use of
  skewness); joint mean–dispersion GLM (Smyth 1989; R package `dglm`); GAMLSS
  with a Normal and with a skewed family (Rigby and Stasinopoulos 2005; R
  package `gamlss`); the homoscedastic PMM-MFP of the present revision.

A1, A3, A4 and A5 stay as they are; they are the homoscedastic case. A3 and A4
are rerun once the non-convergence rule of section 5 is in the code.

**Phase 4 — real data. Exit by 2027-01-14.** The analyses that qualified in
phase 0, in full, with every comparator; the others reported with their
diagnostics as examples where the method is not to be used.

**Phase 5 — manuscript and response letter. Exit by 2027-01-31.** Rewrite of
sections 2–5, the supplement, the response letter with page and line locators
from the `lineno` build, marked copy, prose pass, retention diff against the
frozen R0.

**Phase 6 — reproducibility bundle and author review. Exit by 2027-02-10.**
Everything rerun from scratch from one driver; the journal reruns it.

## 8. Prior art, and what is claimed

Not new, and to be cited as such:

- the optimal combination of a linear and a quadratic estimating function:
  Crowder (1987, Biometrika 74, 591–597); Godambe and Thompson (1989, Journal
  of Statistical Planning and Inference 22, 137–152); used for a conditional
  variance model by Li and Turtle (2000, Journal of Business & Economic
  Statistics 18, 174–186);
- the homoscedastic case: Newey (1988); Im and Schmidt (2008) (already in the
  bibliography);
- joint modelling of mean and dispersion: Smyth (1989, JRSS B 51, 47–60);
  Rigby and Stasinopoulos (2005, JRSS C 54);
- fractional polynomials for a mean, a standard deviation and a skewness
  curve, by maximum likelihood under a parametric family: Royston and Wright
  (1998, JRSS A 161).

All six records were found by title in the Asta corpus on 2026-11-19; none has
been read for this specification. Each is read before it is cited (the claims
above are from memory of the literature), and `/novelty` is run on the claims
below before phase 5.

Candidate claims of the paper, in decreasing order of confidence that they are
new:

1. a function selection procedure for FP models that uses the second-order
   estimating function, with tests valid under a variance model, and its
   selection properties (A3, A7, T5, T6);
2. the pseudo-response form, which turns any weighted least-squares routine
   into the PMM2 version of itself;
3. the explicit statement of where the gain is and is not (T2), including the
   intercept and fitted values in the homoscedastic case, and the diagnostics
   built on it;
4. the estimator itself: not new (see above).

## 9. Risks

- **Phase 0 fails.** Likely enough to be planned for; that is why it is first.
- **T2 leaves little.** With several variance regressors that overlap the mean
  regressors the gain may be a few percent. A6 quantifies it before the paper
  promises anything.
- **Novelty.** The estimator is known; the paper stands on selection and on
  the applied procedure. A referee from the estimating-function or the GAMLSS
  literature may judge that thin.
- **A comparator wins.** GAMLSS with a suitable skewed family is efficient when
  the family is right; the case for PMM2 is robustness to the family
  (T3), which A8 has to show.
- **Size of the change.** The revision changes the method, the title and most
  sections. The editor called the decision "a close one"; the response letter
  has to explain why the change answers the reviewer's points rather than
  replaces the paper.
- **Time.** Thirteen weeks for new theory, code, three studies and a rewrite.
  The dates above leave one week of slack.

## 10. Decisions that are the author's

| | Decision | Default taken here |
|---|---|---|
| D1 | Title (the present one names "survival" and "dose–response", which the revised paper does not cover) | not changed; proposals with the phase 5 draft |
| D2 | Ask the editor for an extension if phase 0 passes but phase 3 runs late | no request before 2027-01-07 |
| D3 | Variance model class | log-linear in covariates, linear terms only |
| D4 | Bayesian FP comparison (reviewer's point) | discussion only, as planned before |
| D5 | `data/r1/prostate/prostate.data`: redistribution terms unclear | not pushed to a public remote until cleared |
| D6 | The journal's reproducibility instructions behind the "Editorial comments" link | needed from the author before phase 6 |

## 11. Phase 0 outcome (2026-11-20)

Run: `R/r1/pilot_variance.R` → `results/r1/pilot_variance/pilot.csv`,
`coefficients.csv`. Before it, statement T2 passed its refuting check on
simulated data (`revision/biomj_r1/checks/t2_variance_check.R`, 4000
replicates per setting: Monte Carlo variance within 6% of T2, coverage 0.938 to
0.953; a slope whose covariate is also a variance regressor keeps 92% to 100%
of the weighted least-squares variance, the other slope 64% to 68%, as T2
predicts for g2 = 0.667).

| Data | Scale | g2 raw | g2 standardised | Variance terms | Diagnostic 1, p | Median ratio | (a) | (b) | (c) |
|---|---|---|---|---|---|---|---|---|---|
| Body fat | natural | 0.994 | 0.994 | 0 | 0.18 | 0.994 | yes | yes | no |
| Body fat | sqrt | 0.956 | 0.944 | 1 | 0.51 | 0.945 | yes | yes | no |
| Body fat | log | 0.787 | 0.861 | 3 | 0.34 | 0.871 | yes | yes | **yes** |
| Boston | natural | 0.997 | 0.956 | 3 | 0.060 | 0.956 | yes | yes | no |
| Boston | sqrt | 1.000 | 0.998 | 1 | 0.047 | 0.998 | yes | no | no |
| Boston | log | 0.994 | 0.980 | 2 | 0.49 | 0.981 | yes | yes | no |
| Abalone | natural | 0.741 | 0.667 | 7 | 2e-35 | 0.705 | yes | no | yes |
| Abalone | sqrt | 0.821 | 0.774 | 7 | 8e-34 | 0.806 | yes | no | yes |
| Abalone | log | 0.923 | 0.889 | 5 | 9e-25 | 0.896 | yes | no | yes |
| PSA | natural | 0.417 | 0.590 | 2 | 0.76 | 0.826 | no | yes | yes |
| PSA | sqrt | 0.731 | 0.892 | 2 | 0.96 | 0.982 | no | yes | no |
| PSA | log | 0.989 | 0.987 | 2 | 0.46 | 0.997 | yes | yes | no |

**Verdict by the letter of rule B': go** — one analysis of twelve qualifies, on
the log scale.

**What that verdict rests on**
(`revision/biomj_r1/checks/pilot_bodyfat_sensitivity.R`, exploratory, written
after the pilot):

- the analysis is percent body fat on the log scale, a scale with no
  subject-matter reason, on which one man with a recorded value of 0 is lost;
- the skewness comes from the lower tail: the two most negative standardised
  residuals belong to recorded values of 0.7% and 3% body fat. Without the
  single most negative residual g2 is 0.894, without the three most negative
  0.940; when the man with 0.7% is left out and the model reselected, the
  median ratio is 0.938 and rule (c) fails;
- a bootstrap 95% interval for g2 is 0.72 to 0.97;
- at face value the gain is 13% in variance, about 7% in standard error.

**The data sets the reviewer named do not qualify.** Boston has no skewness to
use on any scale (g2 at least 0.956). Abalone has it (g2 0.67 to 0.89 after
standardisation), but a log-linear variance in the covariates is rejected
outright (p below 1e-24) and the slopes move by 8 to 11 standard errors. The
response is a count of rings; a variance tied to the mean is the natural model
and is outside the class of this specification (section 2, decision D3).

**Assessment.** The formal go does not give the paper a positive real example
that would survive a referee. The author's decision is needed before phase 1:
(i) proceed on the formal go; (ii) widen the variance class once, to a variance
that depends on the mean, fixing the rule before the fit (this is a second look
at the same data and has to be reported as such); (iii) go back to the narrow
paper, which T2 now explains better than before; (iv) withdraw.

## 12. Second look: a variance that depends on the mean (author's decision, 2026-11-20)

The author chose option (ii) of section 11: the variance class is widened
once. This section is written and committed before any fit of the widened
model to the real data. It is a second look at the same twelve analyses and
is reported as such wherever its result is used. There is no third look.

**Model.** As in section 2, with

    log sigma_i^2 = alpha_0 + theta log mu_i + w_i' alpha,     mu_i = x_i' beta > 0,

the power-of-the-mean variance function of generalised linear models
(theta = 1 for a count with Poisson-type variance, theta = 2 for a constant
coefficient of variation), with covariate terms as before. The model of
section 2 is the case theta = 0. This replaces the first item of section 13
("variance as a function of the mean" out of scope) for the pilot.

**Estimating equations.** The variance now carries information on beta. With
kappa_i = theta sigma_i / mu_i and D = gamma4 + 2 - gamma3^2,

    beta :  sum_i (x_i / sigma_i) { (gamma4 + 2 - gamma3 kappa_i) r_i
                                    + (kappa_i - gamma3)(r_i^2 - 1) } / D = 0
    alpha:  sum_i w~_i { (r_i^2 - 1) - gamma3 r_i } / D = 0,   w~_i = (1, log mu_i, w_i),

    I_bb = X~' diag(gamma4 + 2 - 2 gamma3 kappa_i + kappa_i^2) X~ / D,
    I_ba = X~' diag(kappa_i - gamma3) W~ / D,      I_aa = W~'W~ / D,

and Var(beta^) = (I_bb - I_ba I_aa^{-1} I_ab)^{-1} (statement T2'). With
theta = 0 this is T2. Derived by hand, not proved; it is checked by simulation
(`revision/biomj_r1/checks/t2prime_variance_check.R`) before it is used on the
real data, and if that check fails the pilot is not run.

**Rule B''.** Data, scales and the MFP mean model (powers kept) as in rule B'.
Variance model: intercept, log of the fitted mean, and every covariate
linearly; backward elimination at 5% over all terms, the mean term included;
least squares → variance model → weighted least squares, twice, the fitted
mean in the variance model updated each time. If a fitted mean is not
positive at any stage, the widened model is not defined for that analysis and
the analysis does not qualify under B''.

An analysis qualifies if

- (a) MFP selects a nonlinear function for at least one covariate;
- (b) diagnostic 1 does not reject at 5% (same test and same added regressors
  as in rule B');
- (c) the median over slope coefficients of the variance ratio to weighted
  least squares implied by T2' is at most 0.9;
- (d) (b) and (c) still hold when the observation with the largest absolute
  standardised residual is removed and the variance model, the weights and
  the moments are fitted again (mean powers kept). This condition is new: it
  is the weakness that the body-fat case showed under rule B'.

*Go:* at least one analysis qualifies on the natural or the log scale.
*No-go:* none does; then the choice is between the narrow paper and
withdrawal.

All twelve analyses are reported, with theta^, the variance terms kept,
diagnostics 1–3, the ratios, and (d).

### Outcome of the second look (2026-11-20)

T2' passed its check on simulated data first
(`revision/biomj_r1/checks/t2prime_variance_check.R`, 4000 replicates per
setting, criteria fixed before the run: Monte Carlo variance within 8.5% of T2'
at n = 300 and within 6.1% at n = 1000, coverage 0.931 to 0.950). The check
also shows where the gain goes when the variance follows the mean: with
theta = 2 and a positive skewness close to kappa = theta sigma / mu, PMM2 has
the variance of weighted least squares (ratio 0.999 to 1.025); with the
opposite sign of skewness the ratio is 0.57 to 0.79. When kappa_i equals the
skewness, the weight of the quadratic term in the beta equation is zero; this
is the case for Poisson and Gamma responses, where quasi-likelihood is already
the likelihood score.

Run: `R/r1/pilot_variance2.R` → `results/r1/pilot_variance2/`.

| Data | Scale | theta^ | Variance terms | g2 standardised | Diagnostic 1, p | Median ratio | (a) | (b) | (c) | (d) |
|---|---|---|---|---|---|---|---|---|---|---|
| Body fat | natural | 0 | 0 | 0.994 | 0.18 | 0.994 | yes | yes | no | no |
| Body fat | sqrt | 0 | 1 | 0.944 | 0.51 | 0.945 | yes | yes | no | no |
| Body fat | log | -3.68 | 3 | 0.888 | 0.80 | 0.956 | yes | yes | no | no |
| Boston | natural | 2.32 | 3 | 0.974 | 0.61 | 0.996 | yes | yes | no | no |
| Boston | sqrt | 3.13 | 3 | 1.000 | 0.79 | 0.989 | yes | yes | no | no |
| Boston | log | 0 | 2 | 0.980 | 0.49 | 0.981 | yes | yes | no | no |
| Abalone | natural | — | not defined | — | — | — | yes | no | no | no |
| Abalone | sqrt | -2.46 | 9 | 0.800 | 1e-33 | 0.807 | yes | no | yes | no |
| Abalone | log | -2.23 | 9 | 0.906 | 2e-28 | 0.886 | yes | no | yes | no |
| PSA | natural | 0 | 2 | 0.591 | 0.75 | 0.831 | no | yes | yes | no |
| PSA | sqrt | 0 | 2 | 0.892 | 0.96 | 0.982 | no | yes | no | no |
| PSA | log | 0 | 2 | 0.987 | 0.46 | 0.997 | yes | yes | no | no |

**Verdict: no-go. None of the twelve analyses qualifies under rule B''.**

- Body fat on the log scale, the one case that passed rule B', does not pass
  here: with the mean term in the variance model the median ratio is 0.956.
- Boston: the mean term is kept on two scales and the variance model is
  adequate on all three, but the standardised residuals are not skewed
  (g2 at least 0.974).
- Abalone, natural scale: the widened model is not defined, because the MFP
  mean model gives a negative fitted mean for 2 of 4175 animals
  (`revision/biomj_r1/checks/pilot2_abalone_undefined.R`). On the square-root
  and log scales it is defined, keeps all nine variance terms and is still
  rejected (p below 1e-27), with slopes moving by 7 to 8 standard errors.
- PSA on the natural scale has skewness and an adequate variance model, but no
  nonlinear function is selected, and the gain does not survive the removal of
  one observation (median ratio 0.993).

By this specification there is no third look. The choice returns to the
author: the narrow paper for the location-shift model, with the three
screenings (rules B, B', B'') reported as they are, or withdrawal.

## 13. Out of scope

Variance as a function of the mean; FP functions in the variance model;
censored data; third-order PMM; changes to the EstemPMM package (the revision
code stays self-contained under `R/r1/`).
