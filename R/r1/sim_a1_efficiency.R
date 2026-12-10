#!/usr/bin/env Rscript
# =============================================================================
# R/r1/sim_a1_efficiency.R   — Study A1: efficiency and inference on a known model
#
# Aim        variance of slopes, intercept and fitted means under PMM2 relative
#            to least squares, and coverage of 95% intervals, on a correctly
#            specified FP2 model with a negative power.
# Data       y = 1 + 0.8 / x + 0.6 log(x) + xi,  x ~ U(0.2, 4), FP2 powers (-1, 0);
#            xi from six laws with mean 0 and variance 1 (sim_common.R).
# Estimands  beta1, beta2 (slopes), beta0, fitted mean at x = 2 and at the
#            population mean of the regressors.
# Methods    least squares (LS); PMM2, iterated (PMM); PMM2, one step (PMM1).
# Measures   bias, variance ratio to LS, coverage of the 95% interval with the
#            covariance of Corollary S4 and, for comparison, with the submitted
#            formula g2 * s2 * (X'X)^{-1}; share of data sets without a PMM2 root.
#
# Usage: Rscript --vanilla R/r1/sim_a1_efficiency.R [reps = 10000] [out = results/r1/a1]
# =============================================================================
source("R/r1/pmm2_core.R"); source("R/r1/sim_common.R")
args <- commandArgs(trailingOnly = TRUE)
reps <- if (length(args) >= 1) as.integer(args[1]) else 10000L
out  <- if (length(args) >= 2) args[2] else "results/r1/a1"

BETA  <- c(1, 0.8, 0.6)
X_AT  <- c(1, 1 / 2, log(2))                                   # x = 2
# population means of 1/x and log x for x ~ U(0.2, 4)
X_BAR <- c(1, log(20) / 3.8, (4 * log(4) - 4 - 0.2 * log(0.2) + 0.2) / 3.8)

cells <- expand.grid(n = c(50L, 100L, 200L, 500L, 1000L), law = names(ERR_LAWS),
                     stringsAsFactors = FALSE)
z975 <- qnorm(0.975)

#' One replicate of Study 1.
#'
#' @param cell one-row data frame with the setting (a row of cells).
#' @param r replicate number; not used, run_cells() has set the seed.
#' @return one-row data frame: errors of the five estimands under LS (ls_), PMM2 (pmm_)
#'   and one-step PMM2 (pmm1_), coverage indicators (cov_, covsub_), convergence,
#'   iterations, estimated g2.
one_rep <- function(cell, r) {
  n <- cell$n
  x <- runif(n, 0.2, 4)
  X <- cbind(1, 1 / x, log(x))
  y <- as.numeric(X %*% BETA) + ERR_LAWS[[cell$law]]$r(n)
  f  <- pmm2_fit(X, y)
  o1 <- pmm2_onestep(X, y)
  L <- rbind(diag(3), X_AT, X_BAR)                             # five estimands
  tru <- as.numeric(L %*% BETA)
  est <- function(b) as.numeric(L %*% b)
  se  <- function(V) sqrt(pmax(0, rowSums((L %*% V) * L)))
  V_sub <- f$s2 * f$mom$g2 * chol2inv(chol(crossprod(X)))      # submitted formula
  e_ls <- est(f$coef_ols); e_pm <- est(f$coef); e_p1 <- est(o1$coef)
  cov <- function(e, s) as.numeric(abs(e - tru) <= z975 * s)
  nm <- c("b0", "b1", "b2", "fit2", "fitbar")
  res <- c(setNames(e_ls - tru, paste0("ls_", nm)),
           setNames(e_pm - tru, paste0("pmm_", nm)),
           setNames(e_p1 - tru, paste0("pmm1_", nm)),
           setNames(cov(e_ls, se(f$vcov_ols)), paste0("cov_ls_", nm)),
           setNames(cov(e_pm, se(f$vcov)), paste0("cov_pmm_", nm)),
           setNames(cov(e_p1, se(o1$vcov)), paste0("cov_pmm1_", nm)),
           setNames(cov(e_pm, se(V_sub)), paste0("covsub_pmm_", nm)),
           converged = as.numeric(f$converged), iterations = f$iterations,
           g2_hat = f$mom$g2)
  as.data.frame(t(res))
}

run_cells(cells, reps, one_rep, out, seed0 = 20261101L, cores = sim_cores())
cat("A1 done:", out, "\n")
