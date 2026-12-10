# The two fixed models of the submitted manuscript (GBSG and PBC, log time with
# the censoring indicator ignored): does the error variance depend on the
# regressors? Koenker's studentised Breusch-Pagan test and the PMM2 - LS
# difference in units of its standard error under the location-shift assumption.
# Run from the repository root:
#   Rscript --vanilla revision/biomj_r1/checks/submitted_examples_variance.R
source("R/r1/pmm2_core.R")
#' Koenker's studentised Breusch-Pagan test.
#'
#' @param X design matrix.
#' @param e least-squares residuals.
#' @return named vector: stat, df, p.
koenker <- function(X, e) {
  u <- e^2; fit <- .ols(X, u)
  stat <- nrow(X) * (1 - sum(fit$resid^2) / sum((u - mean(u))^2))
  c(stat = stat, df = ncol(X) - 1, p = stats::pchisq(stat, ncol(X) - 1, lower.tail = FALSE))
}
#' Print the test and the standardised PMM2 - LS differences of one model.
#'
#' @param name title.
#' @param X,y design matrix and response.
report <- function(name, X, y) {
  f <- pmm2_fit(X, y); k <- koenker(X, f$resid_ols)
  se_ls <- sqrt(diag(f$vcov_ols))
  z <- (f$coef - f$coef_ols) / (sqrt(1 - f$mom$g2) * se_ls)
  cat(sprintf("%s: n = %d, skewness %.2f, excess kurtosis %.2f, g2 = %.3f\n",
              name, nrow(X), f$mom$g3, f$mom$g4, f$mom$g2))
  cat(sprintf("  Koenker test: chi2 = %.1f on %d df, p = %.2g\n", k[["stat"]], k[["df"]], k[["p"]]))
  print(round(cbind(ls = f$coef_ols, pmm = f$coef, z_diff = z)[-1, , drop = FALSE], 4))
}
e <- new.env(); utils::data("GBSG", package = "mfp", envir = e); g <- e$GBSG
report("GBSG  log(rfst) ~ tumsize + htreat + age",
       cbind("(Intercept)" = 1, tumsize = g$tumsize, htreat = as.numeric(g$htreat) - 1,
             age = g$age),
       log(g$rfst))
p <- survival::pbc
p <- p[stats::complete.cases(p[, c("time", "age", "bili", "albumin")]), ]
report("PBC   log(time) ~ age + sqrt(bili) + albumin",
       cbind("(Intercept)" = 1, age = p$age, sqrt_bili = sqrt(p$bili), albumin = p$albumin),
       log(p$time))
