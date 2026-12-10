#!/usr/bin/env Rscript
# =============================================================================
# R/r1/sim_a4_glm.R — Study A4: the price against a correctly specified
# parametric fit
#
# Aim        how much is lost by the moment-based fit when a parametric model
#            is right, in estimation (part "fixed") and in model building
#            (part "select").
# Data       covariates and linear predictor eta(x) as in mv_generate(), p = 10;
#            multiplicative response y = exp{eta(x)} * eps with E eps = 1:
#              gamma3   eps ~ Gamma(shape 3)        -> Gamma GLM, log link
#              exp      eps ~ Exponential           -> Gamma GLM, log link
#              lnorm05  log eps ~ N(-0.125, 0.25)   -> Gaussian model for log y
#            On the log scale these are location-shift models,
#            log y = eta(x) + log eps, with skewed errors for the first two.
# Estimands  slopes of eta on the true model (fixed); active set and FP powers
#            (select).
# Methods    fixed:  ML under the true family; LS on log y; PMM2 on log y.
#            select: MFP with the Gamma family and log link, in two versions;
#                    MFP on log y; MFP+PMM and PMM-MFP on log y.
#                    "GLM-MFP (Gamma, log link)" is mfp as distributed: for a
#                    non-Gaussian family it refers deviance differences to
#                    chi-squared with the dispersion fixed at 1, which is right
#                    for the exponential law only and conservative when the
#                    dispersion is below 1 (gamma3: 1/3; lnorm05: 0.28).
#                    "GLM-MFP (scaled deviance)" divides the deviance by a
#                    Pearson estimate of the dispersion taken from a Gamma GLM
#                    with a natural cubic spline (3 df) for every continuous
#                    covariate; this is the quasi-likelihood analysis, valid
#                    for all three laws because Var(y | x) is proportional to
#                    the squared mean in each. Added after the first run
#                    (PROTOCOL.md, amendment 1).
#                    For lnorm05 the Gaussian MFP on log y is the correctly
#                    specified likelihood fit.
# Measures   fixed:  variance of each slope, reported as a ratio to ML.
#            select: as in study A3.
#
# Usage: Rscript --vanilla R/r1/sim_a4_glm.R <fixed|select> [reps] [out]
# =============================================================================
suppressMessages(library(mfp))
source("R/r1/pmm2_core.R"); source("R/r1/mfp_pmm.R"); source("R/r1/sim_common.R")
args <- commandArgs(trailingOnly = TRUE)
part <- if (length(args) >= 1) args[1] else "fixed"
reps <- if (length(args) >= 2) as.integer(args[2]) else if (part == "fixed") 5000L else 1000L
out  <- if (length(args) >= 3) args[3] else file.path("results/r1", paste0("a4_", part))

MULT <- list(
  gamma3  = function(n) rgamma(n, shape = 3, rate = 3),
  exp     = function(n) rexp(n),
  lnorm05 = function(n) exp(rnorm(n, -0.125, 0.5)))

#' Data set of Study 4.
#'
#' @param n sample size.
#' @param law name of an element of MULT.
#' @return data frame with x1 to x10, y and ly = log(y); attribute mu is eta(x).
gen <- function(n, law) {
  d <- mv_generate(n, 10L, "normal", sigma = 0)        # y = eta(x) exactly
  eta <- attr(d, "mu")
  d$y <- exp(eta) * MULT[[law]](n)
  d$ly <- log(d$y)
  attr(d, "mu") <- eta
  d
}
cells <- expand.grid(law = names(MULT), n = c(150L, 300L, 600L), stringsAsFactors = FALSE)

# ---- part "fixed": the true model is known --------------------------------------
#' Design matrix of the true model.
#'
#' @param d data set of gen().
#' @return matrix with the intercept and the six true terms.
true_design <- function(d) cbind(1, log(d$x1), 1 / d$x3, d$x5, d$x6, d$x8, d$x8^2)
SLOPES <- c(0.42, 0.28, 0.40, 0.18, 0.90, -0.225)
#' One replicate of Study 4, part "fixed".
#'
#' @param cell one-row data frame with the setting (a row of cells).
#' @param r replicate number; not used, run_cells() has set the seed.
#' @return one-row data frame: errors of the slopes under maximum likelihood (ml_),
#'   LS (ls_) and PMM2 (pmm_), estimated g2, convergence.
one_fixed <- function(cell, r) {
  d <- gen(cell$n, cell$law); X <- true_design(d)
  ml <- if (cell$law == "lnorm05") .ols(X, d$ly)$coef else
        tryCatch(stats::glm.fit(X, d$y, family = stats::Gamma(link = "log"),
                                start = c(0, SLOPES))$coefficients,
                 error = function(e) rep(NA_real_, 7))
  f <- pmm2_fit(X, d$ly)
  if (!f$converged) f$coef <- pmm2_onestep(X, d$ly)$coef
  nm <- c("logx1", "invx3", "x5", "x6", "x8", "x8sq")
  as.data.frame(t(c(setNames(ml[-1] - SLOPES, paste0("ml_", nm)),
                    setNames(f$coef_ols[-1] - SLOPES, paste0("ls_", nm)),
                    setNames(f$coef[-1] - SLOPES, paste0("pmm_", nm)),
                    g2_hat = f$mom$g2, converged = as.numeric(f$converged))))
}

# ---- part "select": model building -------------------------------------------------
#' Gamma family whose deviance is divided by phi: the fit is unchanged, and mfp's
#' chi-squared tests (which take the dispersion as 1) become scaled-deviance tests.
#'
#' @param phi dispersion.
#' @return family object.
gamma_scaled <- function(phi) {
  fam <- stats::Gamma(link = "log"); dr <- fam$dev.resids
  fam$dev.resids <- function(y, mu, wt) dr(y, mu, wt) / phi
  fam
}
#' Pearson dispersion from a Gamma GLM that is rich in every continuous covariate.
#'
#' @param d data set of gen().
#' @param cont,bin names of the continuous and of the binary covariates.
#' @return estimated dispersion.
pearson_phi <- function(d, cont, bin) {
  X <- cbind(1, do.call(cbind, lapply(cont, function(v) splines::ns(d[[v]], 3))),
             as.matrix(d[bin]))
  f <- stats::glm.fit(X, d$y, family = stats::Gamma(link = "log"))
  sum(((d$y - f$fitted.values) / f$fitted.values)^2) / f$df.residual
}
#' Name the call in which an error was raised, so that dropped replicates can be traced
#'
#' @param name label put before the error message.
#' @param expr expression to evaluate.
#' @return value of expr.
stage <- function(name, expr) tryCatch(expr, error = function(e)
  stop(name, ": ", conditionMessage(e), call. = FALSE))

#' One replicate of Study 4, part "select".
#'
#' @param cell one-row data frame with the setting (a row of cells).
#' @param r replicate number; not used, run_cells() has set the seed.
#' @return data frame with one row per method: selection metrics, error of the linear
#'   predictor, selected model, stopped rounds, estimated dispersion.
one_select <- function(cell, r) {
  d <- gen(cell$n, cell$law); eta <- attr(d, "mu")
  vars <- paste0("x", 1:10)
  cont <- setdiff(vars, c("x5", "x10")); bin <- c("x5", "x10")
  fm_log <- mfp_formula("ly", cont, bin); fm_y <- mfp_formula("y", cont, bin)
  pw  <- function(p) paste(sprintf("%s:%s", names(p), vapply(p, paste, "", collapse = ",")),
                           collapse = ";")
  keep <- function(p) p[vapply(p, length, 1L) > 0]
  # error of the fitted linear predictor, after removing its mean level (the
  # intercepts of the log-scale and GLM fits estimate different constants)
  err <- function(f) { dlt <- f - eta; mean((dlt - mean(dlt))^2) }
  row <- function(method, powers, fit_eta) data.frame(
    method = method, t(selection_metrics(powers)), mse = err(fit_eta), model = pw(keep(powers)))
  ls <- stage("MFP (log y)", mfp_ls(fm_log, d, vars))
  rf <- mfp_refit(ls)
  pm <- stage("PMM-MFP (log y)", pmm_mfp(fm_log, d, vars, start = ls))
  glm_mfp <- function(family) tryCatch(
    mfp::mfp(fm_y, data = d, family = family, select = 0.05, alpha = 0.05, verbose = FALSE),
    error = function(e) NULL)
  gl <- glm_mfp(stats::Gamma(link = "log"))
  phi <- tryCatch(pearson_phi(d, cont, bin), error = function(e) NA_real_)
  gs <- if (is.finite(phi)) glm_mfp(gamma_scaled(phi)) else NULL
  res <- rbind(row("MFP (log y)", ls$powers, fitted(ls$fit)),
               row("MFP+PMM (log y)", rf$powers, rf$fitted),
               row("PMM-MFP (log y)", pm$powers, pm$fitted))
  if (!is.null(gl)) res <- rbind(res, row("GLM-MFP (Gamma, log link)", .mfp_powers(gl, vars),
                                          as.numeric(gl$linear.predictors)))
  if (!is.null(gs)) res <- rbind(res, row("GLM-MFP (scaled deviance)", .mfp_powers(gs, vars),
                                          as.numeric(gs$linear.predictors)))
  # a PMM-MFP round in which mfp did not converge keeps the previous model
  res$mfp_stopped <- ifelse(res$method == "PMM-MFP (log y)", as.numeric(pm$mfp_stopped), NA)
  res$phi_hat <- phi
  res
}

if (part == "fixed") {
  run_cells(cells, reps, one_fixed, out, seed0 = 20261107L, cores = sim_cores())
} else {
  run_cells(cells, reps, one_select, out, seed0 = 20261109L, cores = sim_cores())
}
cat("A4", part, "done:", out, "\n")
