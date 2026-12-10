#!/usr/bin/env Rscript
# =============================================================================
# R/r1/sim_a5_heteroscedastic.R — Study A5: error variance depending on a covariate
#
# Aim        show what PMM2 does when the location-shift assumption fails, and
#            whether the studentised Breusch-Pagan (Koenker) test detects it.
# Data       y = 1 + 0.8 / x + 0.6 log(x) + s(x) * xi, x ~ U(0.2, 4),
#            s(x) = exp{lambda * (log x - E log x)}, lambda in {0, 0.1, 0.2, 0.4};
#            xi: centred Gamma(3) with variance 1, and Normal.
# Estimand   beta2, the coefficient of log(x).
# Methods    LS; PMM2 (iterated; one step when there is no root).
# Measures   bias, standard deviation, root mean squared error, coverage of the
#            95% interval (LS: model-based; PMM2: Corollary S4), rejection rate
#            of the Koenker test at 5%.
#
# Usage: Rscript --vanilla R/r1/sim_a5_heteroscedastic.R [reps = 5000] [out = results/r1/a5]
# =============================================================================
source("R/r1/pmm2_core.R"); source("R/r1/sim_common.R")
args <- commandArgs(trailingOnly = TRUE)
reps <- if (length(args) >= 1) as.integer(args[1]) else 5000L
out  <- if (length(args) >= 2) args[2] else "results/r1/a5"

BETA <- c(1, 0.8, 0.6)
ELOGX <- (4 * log(4) - 4 - 0.2 * log(0.2) + 0.2) / 3.8
cells <- expand.grid(lambda = c(0, 0.1, 0.2, 0.4), n = c(200L, 1000L),
                     law = c("gamma3", "normal"), stringsAsFactors = FALSE)
z975 <- qnorm(0.975)

#' Koenker's studentised Breusch-Pagan statistic: n * R^2 of e^2 on the regressors.
#' @param X design matrix.
#' @param e least-squares residuals.
#' @return p value.
koenker_p <- function(X, e) {
  u <- e^2; fit <- .ols(X, u)
  r2 <- 1 - sum(fit$resid^2) / sum((u - mean(u))^2)
  stats::pchisq(nrow(X) * r2, df = ncol(X) - 1, lower.tail = FALSE)
}

#' One replicate of Study 2.
#'
#' @param cell one-row data frame with the setting (a row of cells).
#' @param r replicate number; not used, run_cells() has set the seed.
#' @return one-row data frame: errors of the slope of log(x) (ls, pmm), coverage
#'   indicators, rejection by the Koenker test, convergence.
one_rep <- function(cell, r) {
  n <- cell$n
  x <- runif(n, 0.2, 4)
  X <- cbind(1, 1 / x, log(x))
  y <- as.numeric(X %*% BETA) +
       exp(cell$lambda * (log(x) - ELOGX)) * ERR_LAWS[[cell$law]]$r(n)
  f <- pmm2_fit(X, y)
  if (!f$converged) { o <- pmm2_onestep(X, y); f$coef <- o$coef; f$vcov <- o$vcov }
  data.frame(ls = f$coef_ols[3] - BETA[3], pmm = f$coef[3] - BETA[3],
             cov_ls = as.numeric(abs(f$coef_ols[3] - BETA[3]) <= z975 * sqrt(f$vcov_ols[3, 3])),
             cov_pmm = as.numeric(abs(f$coef[3] - BETA[3]) <= z975 * sqrt(f$vcov[3, 3])),
             koenker_reject = as.numeric(koenker_p(X, f$resid_ols) < 0.05),
             converged = as.numeric(f$converged))
}

run_cells(cells, reps, one_rep, out, seed0 = 20261105L, cores = sim_cores())
cat("A5 done:", out, "\n")
