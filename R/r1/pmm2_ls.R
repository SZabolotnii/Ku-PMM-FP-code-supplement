# =============================================================================
# R/r1/pmm2_ls.R — PMM2 for a regression with a log-linear variance function
# (SPEC_variance_function.md, sections 2-4 and 6)
#
# Model:  y_i = x_i' beta + sigma_i eps_i,   log sigma_i^2 = w_i' alpha,
#         eps_i independent, mean 0, variance 1, skewness g3 and excess
#         kurtosis g4 that do not depend on the covariates.
# First column of X and of W is the intercept.
#
# Estimating equations (r_i = (y_i - x_i' beta) / sigma_i, D = g4 + 2 - g3^2):
#     beta :  sum_i (x_i / sigma_i) { (g4 + 2) r_i - g3 (r_i^2 - 1) } / D = 0
#     alpha:  sum_i w_i { (r_i^2 - 1) - g3 r_i } / D = 0
# with information blocks
#     I_bb = (g4+2) X~'X~ / D,   I_ba = -g3 X~'W / D,   I_aa = W'W / D,
# X~ the matrix of rows x_i / sigma_i. Profiling out alpha (statement T2):
#     Var(beta^) = g2 { X~' (I - (1 - g2) P_W) X~ }^{-1},   g2 = 1 - g3^2 / (g4 + 2).
#
# Status: the formulas are those of the specification, checked by simulation in
# revision/biomj_r1/checks/t2_variance_check.R.
# =============================================================================

#' Weighted least squares.
#'
#' @param X design matrix; the first column is the intercept.
#' @param y response.
#' @param s2 error variances.
#' @return list: coef, fitted, resid.
.wls <- function(X, y, s2) {
  w <- 1 / sqrt(s2)
  b <- .ols(X * w, y * w)$coef
  list(coef = b, fitted = as.numeric(X %*% b), resid = as.numeric(y - X %*% b))
}

#' Gamma GLM with log link by Fisher scoring with step halving on the deviance.
#' The scoring step is alpha + (W'W)^{-1} W'(u / mu - 1). stats::glm.fit solves
#' the same equations but diverged on the Abalone data (a few observations with
#' extreme covariate values), which is why the iteration is written out.
#'
#' @param W design matrix.
#' @param u positive response.
#' @param start starting values.
#' @param maxit,tol iteration limit and tolerance of the deviance.
#' @return list: coefficients, fitted.values, df.residual, converged.
.gamma_log_fit <- function(W, u, start, maxit = 200L, tol = 1e-10) {
  dev <- function(a) {
    mu <- exp(as.numeric(W %*% a))
    if (any(!is.finite(mu)) || any(mu <= 0)) return(Inf)
    2 * sum(-log(u / mu) + (u - mu) / mu)
  }
  R <- chol(crossprod(W)); a <- start; d0 <- dev(a); converged <- FALSE
  for (it in seq_len(maxit)) {
    mu <- exp(as.numeric(W %*% a))
    step <- backsolve(R, forwardsolve(t(R), crossprod(W, u / mu - 1)))
    t <- 1
    repeat {
      a1 <- a + t * as.numeric(step); d1 <- dev(a1)
      if (d1 <= d0 || t < 1e-8) break
      t <- t / 2
    }
    if (d1 > d0) break                               # no descent: stop at a
    done <- abs(d0 - d1) <= tol * (abs(d0) + 0.1)
    a <- a1; d0 <- d1
    if (done) { converged <- TRUE; break }
  }
  mu <- exp(as.numeric(W %*% a))
  list(coefficients = stats::setNames(a, colnames(W)), fitted.values = mu,
       df.residual = nrow(W) - ncol(W), converged = converged)
}

#' Log-linear variance model for squared residuals u: Gamma GLM with log link;
#' with select = TRUE, backward elimination at `level` (t tests with the Pearson
#' dispersion; the intercept stays).
#'
#' @param u squared residuals.
#' @param Wfull candidate variance regressors; the first column is the intercept.
#' @param select eliminate terms backwards?
#' @param level level of the elimination.
#' @return list: W (selected regressors), alpha, s2 (fitted variances), terms, scale.
variance_model <- function(u, Wfull, select = TRUE, level = 0.05) {
  u <- pmax(u, 1e-10 * mean(u))                      # the Gamma deviance needs u > 0
  # Centre and scale the regressors: the same model and the same column space,
  # but iterations that do not overflow when covariates are of different size.
  # alpha is therefore on the standardised scale.
  sc <- c("(Intercept)" = 1)
  if (ncol(Wfull) > 1L) {
    Z <- scale(Wfull[, -1, drop = FALSE])
    ok <- attr(Z, "scaled:scale") > 0
    sc <- c(sc, attr(Z, "scaled:scale")[ok])
    Wfull <- cbind(Wfull[, 1, drop = FALSE], Z[, ok, drop = FALSE])
  }
  names(sc) <- colnames(Wfull)
  keep <- colnames(Wfull)
  repeat {
    W <- Wfull[, keep, drop = FALSE]
    # start from the least-squares regression of log u (Harvey 1976), with the
    # intercept moved so that the fitted variances have the mean of u
    a0 <- .ols(W, log(u))$coef
    a0[1] <- a0[1] + log(mean(u) / mean(exp(as.numeric(W %*% a0))))
    g <- .gamma_log_fit(W, u, a0)
    if (any(is.na(g$coefficients))) {                # aliased column: drop it and refit
      keep <- keep[!is.na(g$coefficients)]; next
    }
    if (!select || length(keep) == 1L) break
    mu <- g$fitted.values
    phi <- sum(((u - mu) / mu)^2) / g$df.residual    # Pearson dispersion
    se <- sqrt(phi * diag(chol2inv(chol(crossprod(W)))))   # log link, Gamma: unit weights
    p <- 2 * stats::pt(abs(g$coefficients / se), g$df.residual, lower.tail = FALSE)
    p[1] <- 0
    if (max(p) < level) break
    keep <- keep[-which.max(p)]
  }
  list(W = W, alpha = g$coefficients, s2 = as.numeric(g$fitted.values), terms = keep[-1],
       scale = sc[keep])
}

#' Least squares -> variance model -> weighted least squares (`rounds` times),
#' then one scoring step of the joint equations.
#'
#' With mean_term = TRUE the variance model also contains theta * log mu_i,
#' mu_i = x_i' beta (specification, section 12). The variance then carries
#' information on beta; with kappa_i = theta sigma_i / mu_i,
#'     beta :  sum_i (x_i / sigma_i) { (g4 + 2 - g3 kappa_i) r_i
#'                                     + (kappa_i - g3)(r_i^2 - 1) } / D = 0,
#'     I_bb = X~' diag(g4 + 2 - 2 g3 kappa_i + kappa_i^2) X~ / D,
#'     I_ba = X~' diag(kappa_i - g3) W / D,      I_aa = W'W / D,
#'     Var(beta^) = (I_bb - I_ba I_aa^{-1} I_ab)^{-1}        (statement T2'),
#' which is T2 when theta = 0. If a fitted mean is not positive the model is not
#' defined and the function returns list(defined = FALSE).
#'
#' @param X,y design matrix and response.
#' @param Wfull candidate variance regressors; the first column is the intercept.
#' @param select,level backward elimination of the variance regressors, and its level.
#' @param rounds number of variance-model rounds.
#' @param mean_term add theta * log(mean) to the variance model?
#' @return list with the PMM2 and the weighted least-squares coefficients (coef,
#'   coef_wls) and covariances (vcov, vcov_wls), the variance model and the moments.
pmm2_ls_fit <- function(X, y, Wfull, select = TRUE, level = 0.05, rounds = 2L,
                        mean_term = FALSE) {
  p <- ncol(X)
  f <- .ols(X, y); f$fitted <- as.numeric(y - f$resid)
  e <- f$resid
  mom_raw <- pmm2_moments(e)
  for (k in seq_len(rounds)) {
    Wk <- Wfull
    if (mean_term) {
      if (any(f$fitted <= 0)) return(list(defined = FALSE))
      Wk <- cbind(Wfull[, 1, drop = FALSE], log_mean = log(f$fitted), Wfull[, -1, drop = FALSE])
    }
    vm <- variance_model(e^2, Wk, select, level)
    f <- .wls(X, y, vm$s2); e <- f$resid
  }
  if (mean_term && any(f$fitted <= 0)) return(list(defined = FALSE))
  sig <- sqrt(vm$s2); r <- e / sig; W <- vm$W
  mom <- pmm2_moments(r); g3 <- mom$g3; g4 <- mom$g4
  D <- g4 + 2 - g3^2
  # alpha is on the standardised scale of the variance regressors; theta is the
  # coefficient of log mu itself
  theta <- if ("log_mean" %in% vm$terms) vm$alpha[["log_mean"]] / vm$scale[["log_mean"]] else 0
  kappa <- if (theta != 0) theta * sig / f$fitted else rep(0, length(y))

  Xt <- X / sig
  V_wls <- chol2inv(chol(crossprod(Xt)))
  I_bb <- crossprod(Xt * sqrt(g4 + 2 - 2 * g3 * kappa + kappa^2)) / D
  I_ba <- crossprod(Xt, (kappa - g3) * W) / D
  I_aa <- crossprod(W) / D
  V_pmm <- chol2inv(chol(I_bb - I_ba %*% solve(I_aa, t(I_ba))))

  U <- c(crossprod(Xt, (g4 + 2 - g3 * kappa) * r + (kappa - g3) * (r^2 - 1)),
         crossprod(W, (r^2 - 1) - g3 * r)) / D
  Info <- rbind(cbind(I_bb, I_ba), cbind(t(I_ba), I_aa))
  step <- tryCatch(solve(Info, U), error = function(e) rep(0, length(U)))
  nm <- colnames(X)
  dimnames(V_wls) <- dimnames(V_pmm) <- list(nm, nm)
  list(defined = TRUE, coef = stats::setNames(f$coef + step[seq_len(p)], nm),
       coef_wls = stats::setNames(f$coef, nm),
       alpha = vm$alpha + step[p + seq_len(ncol(W))], alpha_start = vm$alpha,
       theta = theta, kappa = kappa,
       vcov = V_pmm, vcov_wls = V_wls,
       variance_ratio = stats::setNames(diag(V_pmm) / diag(V_wls), nm),
       sigma = sig, r = r, fitted_wls = f$fitted, W = W, variance_terms = vm$terms,
       mom = mom, mom_raw = mom_raw)
}

#' Studentised score test of u against the regressors `extra`, given W.
#'
#' @param u variable to test.
#' @param W regressors of the null model.
#' @param extra additional regressors.
#' @return named vector; element p is the p value.
score_test <- function(u, W, extra) {
  u0 <- .ols(W, u)$resid
  qz <- qr(cbind(W, extra))
  stat <- length(u) * sum(qr.fitted(qz, u0)^2) / sum(u0^2)
  df <- qz$rank - qr(W)$rank
  c(stat = stat, df = df, p = stats::pchisq(stat, df, lower.tail = FALSE))
}
