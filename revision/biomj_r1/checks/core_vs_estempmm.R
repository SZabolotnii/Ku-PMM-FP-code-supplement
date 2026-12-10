# Check that R/r1/pmm2_core.R solves the same estimating equation as
# EstemPMM::lm_pmm2 (the estimator behind the submitted results), and that the
# one-step estimator is least squares on the pseudo-response.
# The PMM2 equation is quadratic in the coefficients and can have no real root
# in a small sample; such data sets are counted, and both solvers must flag them.
# Run from the repository root: Rscript --vanilla revision/biomj_r1/checks/core_vs_estempmm.R
suppressMessages(library(EstemPMM))
source("R/r1/pmm2_core.R")
set.seed(20261119)
worst <- 0; worst_step <- 0; n_both <- 0; n_none <- 0; n_split <- 0
for (r in 1:200) {
  n <- sample(c(60, 150, 400), 1)
  x <- runif(n, 0.2, 4)
  err <- switch(sample(3, 1), rgamma(n, 3) - 3, rexp(n) - 1, rlnorm(n, 0, 0.6) - exp(0.18))
  y <- 1 + 0.8 * log(x) - 0.5 / x + err
  d <- data.frame(y = y, z1 = log(x), z2 = 1 / x)
  ref <- suppressWarnings(lm_pmm2(y ~ z1 + z2, data = d, tol = 1e-10, max_iter = 200))
  X <- cbind(1, d$z1, d$z2)
  mine <- pmm2_fit(X, y, tol = 1e-10, max_iter = 200)
  one  <- pmm2_onestep(X, y)
  c_ref <- isTRUE(ref@convergence)
  if (mine$converged && c_ref) {
    n_both <- n_both + 1
    se <- sqrt(diag(mine$vcov))
    worst <- max(worst, max(abs(mine$coef - as.numeric(ref@coefficients)) / se))
  } else if (!mine$converged && !c_ref) n_none <- n_none + 1 else n_split <- n_split + 1
  # one-step equals lm on the pseudo-response exactly
  o <- lm(y ~ z1 + z2, d)
  yt <- pmm2_pseudo(y, resid(o))
  worst_step <- max(worst_step, max(abs(one$coef - coef(lm(yt ~ z1 + z2, d)))))
}
cat(sprintf("both solvers converged: %d of 200; neither: %d; only one: %d\n",
            n_both, n_none, n_split))
cat(sprintf("max |core - lm_pmm2| in standard-error units where both converged: %.2e\n", worst))
cat(sprintf("max |one-step - lm(pseudo-response)|: %.2e\n", worst_step))
cat(if (worst < 1e-6 && worst_step < 1e-8 && n_split == 0) "PASS\n" else "FAIL\n")
