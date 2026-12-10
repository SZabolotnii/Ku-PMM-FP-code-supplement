#!/usr/bin/env Rscript
# =============================================================================
# R/r1/sim_a3_multivariable.R — Study A3: multivariable model building
#
# Aim        selection of covariates and of FP functions, and error of the
#            fitted mean, for MFP with and without the PMM2 score.
# Data       mv_generate() in sim_common.R: p = 10, 20, 50 covariates (every
#            fifth binary, the others uniform on [0.2, 4], AR(1) Gaussian copula
#            with rho = 0.5); five active covariates with known FP powers;
#            additive errors with mean 0 and variance 1 from six laws.
# Estimands  the active set; the FP powers of each active covariate; the mean
#            function at the observed covariate values.
# Methods    MFP      standard MFP (mfp, Gaussian, select = alpha = 0.05), LS
#            MFP+PMM  the same selection, PMM2 coefficients
#            PMM-MFP  MFP on the pseudo-response, PMM2 coefficients
# Measures   covariate level: power (TPR), FDR, F1; function level (selected
#            powers equal to the true ones): power, FDR, F1; probability that
#            the whole model is exactly right; mean squared error of the fitted
#            mean; number of selection rounds; run time.
#
# Usage: Rscript --vanilla R/r1/sim_a3_multivariable.R [reps = 1000] [out = results/r1/a3] [p]
# The optional third argument restricts the run to one value of p, so that the
# costly p = 50 cells can be run with their own number of replicates
# (out = results/r1/a3_p10, a3_p20, a3_p50; see revision/biomj_r1/PROTOCOL.md).
# =============================================================================
suppressMessages(library(mfp))
source("R/r1/pmm2_core.R"); source("R/r1/mfp_pmm.R"); source("R/r1/sim_common.R")
args <- commandArgs(trailingOnly = TRUE)
reps <- if (length(args) >= 1) as.integer(args[1]) else 1000L
out  <- if (length(args) >= 2) args[2] else "results/r1/a3"

cells <- expand.grid(law = names(ERR_LAWS), n = c(150L, 300L, 600L), p = c(10L, 20L, 50L),
                     stringsAsFactors = FALSE)
if (length(args) >= 3) cells <- cells[cells$p == as.integer(args[3]), , drop = FALSE]

#' One replicate of Study 3.
#'
#' @param cell one-row data frame with the setting (a row of cells).
#' @param r replicate number; not used, run_cells() has set the seed.
#' @return data frame with one row per method: selection metrics, mean squared error,
#'   run time, flags of the PMM-MFP rounds, estimated g2, selected model.
one_rep <- function(cell, r) {
  d <- mv_generate(cell$n, cell$p, cell$law)
  mu <- attr(d, "mu"); vars <- setdiff(names(d), "y")
  fm <- mfp_formula("y", attr(d, "cont"), attr(d, "bin"))
  t0 <- proc.time()[["elapsed"]]
  # a replicate is dropped for all methods only when the standard MFP fit stops;
  # a PMM-MFP round that stops keeps the previous model (flag mfp_stopped)
  ls <- tryCatch(mfp_ls(fm, d, vars), error = function(e)
    stop("MFP: ", conditionMessage(e), call. = FALSE))
  t1 <- proc.time()[["elapsed"]]
  rf <- mfp_refit(ls)
  pm <- pmm_mfp(fm, d, vars, start = ls); t2 <- proc.time()[["elapsed"]]
  mse <- function(f) mean((f - mu)^2)
  pw  <- function(p) paste(sprintf("%s:%s", names(p), vapply(p, paste, "", collapse = ",")),
                           collapse = ";")
  keep <- function(p) p[vapply(p, length, 1L) > 0]
  rbind(
    data.frame(method = "MFP", t(selection_metrics(ls$powers)), mse = mse(fitted(ls$fit)),
               time = t1 - t0, rounds = NA, stable = NA, fallback = NA, mfp_stopped = NA,
               g2_hat = pmm2_moments(resid(ls$fit))$g2, model = pw(keep(ls$powers))),
    data.frame(method = "MFP+PMM", t(selection_metrics(rf$powers)), mse = mse(rf$fitted),
               time = NA, rounds = NA, stable = NA, fallback = as.numeric(rf$fallback),
               mfp_stopped = NA, g2_hat = rf$mom$g2, model = pw(keep(rf$powers))),
    data.frame(method = "PMM-MFP", t(selection_metrics(pm$powers)), mse = mse(pm$fitted),
               time = t2 - t1, rounds = pm$rounds, stable = as.numeric(pm$stable),
               fallback = as.numeric(pm$fallback), mfp_stopped = as.numeric(pm$mfp_stopped),
               g2_hat = pm$mom$g2, model = pw(keep(pm$powers))))
}

run_cells(cells, reps, one_rep, out, seed0 = 20261103L, cores = sim_cores())
cat("A3 done:", out, "\n")
