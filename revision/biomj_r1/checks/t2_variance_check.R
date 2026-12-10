#!/usr/bin/env Rscript
# =============================================================================
# revision/biomj_r1/checks/t2_variance_check.R
#
# Refuting check of statement T2 of SPEC_variance_function.md, run before the
# formula is used on real data: under a log-linear variance the PMM2 slope
# variance is  g2 { X~'(I - (1 - g2) P_W) X~ }^{-1}, so the gain over weighted
# least squares is g2 only for the part of the weighted mean regressors that is
# orthogonal to the variance regressors.
#
# Design: x1, x2 independent uniform on (0.5, 3); mean 1 + 0.5 x1 + 0.5 log x2;
# log sigma^2 = lambda * (x1 - 1.75); errors Gamma(3), centred and scaled.
# The variance model is given (intercept and x1, no selection). x1 is in both
# models, x2 only in the mean, so T2 predicts less gain for the x1 slope.
#
# The check fails if, in any setting, the Monte Carlo variance of a slope
# differs from the mean of its T2 variance by more than 10%, or the coverage of
# the nominal 95% interval is outside 0.93-0.97, or the Monte Carlo variance
# ratio to weighted least squares is not below 1 for the x2 slope.
#
# Usage (from the track root):
#   Rscript --vanilla revision/biomj_r1/checks/t2_variance_check.R [reps = 4000]
# =============================================================================
source("R/r1/pmm2_core.R"); source("R/r1/pmm2_ls.R")
args <- commandArgs(trailingOnly = TRUE)
reps <- if (length(args) >= 1) as.integer(args[1]) else 4000L
set.seed(20261120)
beta <- c(1, 0.5, 0.5)

#' One replicate.
#'
#' @param n sample size.
#' @param lambda strength of the variance function.
#' @return vector: errors of PMM2 and WLS, their variances, coverage, g2.
one <- function(n, lambda) {
  x1 <- runif(n, 0.5, 3); x2 <- runif(n, 0.5, 3)
  X <- cbind("(Intercept)" = 1, x1 = x1, logx2 = log(x2))
  W <- cbind("(Intercept)" = 1, x1 = x1)
  eps <- (rgamma(n, shape = 3) - 3) / sqrt(3)
  y <- as.numeric(X %*% beta) + exp(lambda * (x1 - 1.75) / 2) * eps
  f <- pmm2_ls_fit(X, y, W, select = FALSE)
  se <- sqrt(diag(f$vcov))
  c(pmm = f$coef - beta, wls = f$coef_wls - beta, v = diag(f$vcov), vw = diag(f$vcov_wls),
    cov = as.numeric(abs(f$coef - beta) <= stats::qnorm(0.975) * se), g2 = f$mom$g2)
}

ok <- TRUE; rows <- list()
for (n in c(300L, 1000L)) for (lambda in c(0, 0.6, 1.2)) {
  R <- t(replicate(reps, one(n, lambda)))
  for (k in 2:3) {                                   # the two slopes
    nm <- c("x1", "logx2")[k - 1]
    # columns of R: PMM2 error 1:3, WLS error 4:6, T2 variance 7:9, WLS variance
    # 10:12, coverage indicator 13:15, g2
    v_mc <- stats::var(R[, k]); v_t2 <- mean(R[, 6 + k]); v_wls <- stats::var(R[, 3 + k])
    cover <- mean(R[, 12 + k])
    pass <- abs(v_mc / v_t2 - 1) <= 0.10 && cover >= 0.93 && cover <= 0.97 &&
            (nm != "logx2" || v_mc / v_wls < 1)
    ok <- ok && pass
    rows[[length(rows) + 1L]] <- data.frame(
      n = n, lambda = lambda, slope = nm, g2_hat = mean(R[, "g2"]),
      var_mc = v_mc, var_t2 = v_t2, mc_over_t2 = v_mc / v_t2,
      ratio_to_wls_mc = v_mc / v_wls, ratio_to_wls_t2 = v_t2 / mean(R[, 9 + k]),
      bias = mean(R[, k]), coverage = cover, pass = pass)
  }
}
out <- do.call(rbind, rows)
print(out, digits = 3, row.names = FALSE)
cat(if (ok) "\nPASS\n" else "\nFAIL\n")
if (!ok) quit(status = 1)
