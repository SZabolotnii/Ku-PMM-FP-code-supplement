# Refuting check for Theorem 3.2 (homoskedastic reduction): does the plug-in PMM2
# estimator reduce the variance of the INTERCEPT and of a fitted value by g2,
# or only the variance of the slopes?  y = b0 + b1*sqrt(x) + xi, xi centred Gamma(3).
suppressMessages(library(EstemPMM))
set.seed(20261119)
M <- 4000; n <- 500; b <- c(1, 0.5); xstar <- 2
g2_th <- 1 - (2 / sqrt(3))^2 / (2 + 2)          # Gamma(3): g3 = 2/sqrt(3), g4 = 2
res <- matrix(NA_real_, M, 8)
cover <- matrix(NA, M, 3)                        # nominal 95% CI from g2*s2*(X'X)^-1
for (r in seq_len(M)) {
  x <- runif(n, 0.1, 3); z <- sqrt(x)
  y <- b[1] + b[2] * z + (rgamma(n, 3, 1) - 3)
  d <- data.frame(y = y, z = z)
  fo <- lm(y ~ z, d); fp <- suppressWarnings(lm_pmm2(y ~ z, data = d))
  co <- coef(fo); cp <- as.numeric(fp@coefficients)
  xs <- c(1, sqrt(xstar)); xb <- c(1, mean(z))
  res[r, ] <- c(co, cp, sum(xs * co), sum(xs * cp), sum(xb * co), sum(xb * cp))
  # the manuscript's SE formula (R/utils_estimators.R, .pmm_fp_matched)
  m2 <- fp@m2; c3 <- fp@m3 / m2^1.5; c4 <- fp@m4 / m2^2 - 3
  g2h <- 1 - c3^2 / (2 + c4)
  V <- solve(crossprod(cbind(1, z))) * m2 * g2h
  se <- c(sqrt(diag(V)), sqrt(drop(t(xs) %*% V %*% xs)))
  est <- c(cp, sum(xs * cp)); tru <- c(b, sum(xs * b))
  cover[r, ] <- abs(est - tru) <= qnorm(0.975) * se
}
v <- apply(res, 2, var)
cat(sprintf("theoretical g2 = %.3f  (M = %d, n = %d)\n", g2_th, M, n))
cat(sprintf("slope      Var(PMM)/Var(OLS) = %.3f\n", v[4] / v[2]))
cat(sprintf("intercept  Var(PMM)/Var(OLS) = %.3f\n", v[3] / v[1]))
cat(sprintf("fit at x*=2      ratio       = %.3f\n", v[6] / v[5]))
cat(sprintf("fit at mean(z)   ratio       = %.3f\n", v[8] / v[7]))
cat(sprintf("coverage of the g2-formula 95%% CI: intercept %.3f, slope %.3f, fit at x*=2 %.3f\n",
            mean(cover[, 1]), mean(cover[, 2]), mean(cover[, 3])))
