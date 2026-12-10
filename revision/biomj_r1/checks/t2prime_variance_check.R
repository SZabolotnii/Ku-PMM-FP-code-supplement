#!/usr/bin/env Rscript
# =============================================================================
# revision/biomj_r1/checks/t2prime_variance_check.R
#
# Refuting check of statement T2' of SPEC_variance_function.md, section 12, run
# before the formula is used on real data: with a variance that is a power of
# the mean, sigma_i^2 = phi mu_i^theta, the PMM2 covariance of beta^ is
# (I_bb - I_ba I_aa^{-1} I_ab)^{-1} with the blocks given there.
#
# Design: x1, x2 independent uniform on (0.5, 3); mu = 2 + 0.5 x1 + 0.5 log x2;
# sigma^2 = 0.25 mu^theta, theta = 1, 2; errors +/- a centred and scaled
# Gamma(3), so the skewness is +1.155 or -1.155. The variance model is given
# (intercept and log mu, no selection). T2' predicts almost no gain when
# kappa = theta sigma / mu is close to the skewness (theta = 2, positive skew:
# kappa = 1) and a large one when they have opposite signs.
#
# Criteria, fixed before the first run. At n = 1000: Monte Carlo variance of
# each slope within 10% of the mean T2' variance, coverage of the nominal 95%
# interval within 0.93-0.97. At n = 300: within 15% and 0.92-0.97. The check
# fails if any setting fails.
#
# Usage (from the track root):
#   Rscript --vanilla revision/biomj_r1/checks/t2prime_variance_check.R [reps = 4000]
# =============================================================================
source("R/r1/pmm2_core.R"); source("R/r1/pmm2_ls.R")
args <- commandArgs(trailingOnly = TRUE)
reps <- if (length(args) >= 1) as.integer(args[1]) else 4000L
set.seed(20261121)
beta <- c(2, 0.5, 0.5)

#' One replicate.
#'
#' @param n sample size.
#' @param theta exponent of the mean in the variance.
#' @param sgn sign of the skewness.
#' @return numeric vector, see the loop below for its elements.
one <- function(n, theta, sgn) {
  x1 <- runif(n, 0.5, 3); x2 <- runif(n, 0.5, 3)
  X <- cbind("(Intercept)" = 1, x1 = x1, logx2 = log(x2))
  mu <- as.numeric(X %*% beta)
  eps <- sgn * (rgamma(n, shape = 3) - 3) / sqrt(3)
  y <- mu + sqrt(0.25 * mu^theta) * eps
  f <- pmm2_ls_fit(X, y, X[, 1, drop = FALSE], select = FALSE, mean_term = TRUE)
  if (!f$defined) return(rep(NA_real_, 17))
  se <- sqrt(diag(f$vcov))
  c(f$coef - beta, f$coef_wls - beta, diag(f$vcov), diag(f$vcov_wls),
    as.numeric(abs(f$coef - beta) <= stats::qnorm(0.975) * se), f$mom$g2, f$theta)
}

ok <- TRUE; rows <- list()
for (n in c(300L, 1000L)) for (theta in c(1, 2)) for (sgn in c(1, -1)) {
  R <- t(replicate(reps, one(n, theta, sgn)))
  undefined <- mean(is.na(R[, 1])); R <- R[!is.na(R[, 1]), , drop = FALSE]
  tol <- if (n >= 1000L) 0.10 else 0.15; lo <- if (n >= 1000L) 0.93 else 0.92
  for (k in 2:3) {
    # columns of R: PMM2 error 1:3, WLS error 4:6, T2' variance 7:9, WLS variance
    # 10:12, coverage indicator 13:15, g2, theta^
    v_mc <- stats::var(R[, k]); v_t2 <- mean(R[, 6 + k]); v_wls <- stats::var(R[, 3 + k])
    cover <- mean(R[, 12 + k])
    pass <- abs(v_mc / v_t2 - 1) <= tol && cover >= lo && cover <= 0.97
    ok <- ok && pass
    rows[[length(rows) + 1L]] <- data.frame(
      n = n, theta = theta, skew = sgn * 2 / sqrt(3), slope = c("x1", "logx2")[k - 1],
      theta_hat = mean(R[, 17]), mc_over_t2 = v_mc / v_t2,
      ratio_to_wls_mc = v_mc / v_wls, ratio_to_wls_t2 = v_t2 / mean(R[, 9 + k]),
      bias = mean(R[, k]), coverage = cover, undefined = undefined, pass = pass)
  }
}
out <- do.call(rbind, rows)
options(width = 160)
print(out, digits = 3, row.names = FALSE)
cat(if (ok) "\nPASS\n" else "\nFAIL\n")
if (!ok) quit(status = 1)
