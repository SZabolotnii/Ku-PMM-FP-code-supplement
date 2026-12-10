# =============================================================================
# R/r1/pmm2_core.R
# Second-order polynomial maximisation (PMM2) for a regression that is linear in
# its coefficients, written out in full so that the revision's results do not
# depend on a development branch of any package.
#
# Model: y = X b + xi, first column of X is the intercept, xi independent of X
# with E xi = 0 and four finite moments.
#
# Estimating equation (moments m2, m3, m4 fixed at the least-squares residuals):
#     sum_i x_i * psi(e_i) = 0,   psi(e) = e - a * (e^2 - m2),
#     a = m3 / (m4 - m2^2),       e_i = y_i - x_i' b.
# In standardised form psi is u - [g3 / (2 + g4)] (u^2 - 1), the score of the
# submitted manuscript; EstemPMM::lm_pmm2 solves the same equation
# (checks/core_vs_estempmm.R compares the two).
#
# One Fisher-scoring step from least squares is least squares on the
# pseudo-response  y~ = y - a * (e_ols^2 - m2)  (pmm2_pseudo, pmm2_onestep).
#
# Covariance (moments estimated from the residuals):
#     V = s2 * { g2 * (X'X)^{-1} + (1 - g2) * e1 e1' / n },
#     g2 = 1 - g3^2 / (2 + g4).
# The factor g2 applies to slopes; the mean level keeps the variance s2 / n.
# =============================================================================

#' Central moments of a residual vector and the PMM2 constants derived from them.
#'
#' @param e residuals.
#' @return list: central moments m2, m3, m4; skewness g3; excess kurtosis g4; the
#'   constant a of the estimating equation; the efficiency factor g2.
pmm2_moments <- function(e) {
  e  <- e - mean(e)
  m2 <- mean(e^2); m3 <- mean(e^3); m4 <- mean(e^4)
  den <- m4 - m2^2                       # = m2^2 * (2 + g4) > 0 unless e is two-point
  g3 <- m3 / m2^1.5
  g4 <- m4 / m2^2 - 3
  g2 <- if (den > 0) 1 - m3^2 / (m2 * den) else 1
  list(m2 = m2, m3 = m3, m4 = m4, g3 = g3, g4 = g4,
       a = if (den > 0) m3 / den else 0,
       g2 = min(max(g2, 0), 1))
}

#' Pseudo-response: least squares on it is the one-step PMM2 estimator.
#'
#' @param y response.
#' @param e least-squares residuals.
#' @param mom result of pmm2_moments(e).
#' @return numeric vector, the pseudo-response.
pmm2_pseudo <- function(y, e, mom = pmm2_moments(e)) {
  y - mom$a * (e^2 - mom$m2)
}

#' Covariance of the PMM2 coefficients; the first column of X must be the intercept.
#'
#' @param X design matrix.
#' @param s2 residual variance.
#' @param g2 efficiency factor.
#' @return covariance matrix of the coefficients.
pmm2_vcov <- function(X, s2, g2) {
  n <- nrow(X)
  V <- g2 * chol2inv(chol(crossprod(X)))
  V[1, 1] <- V[1, 1] + (1 - g2) / n
  V <- s2 * V
  dimnames(V) <- list(colnames(X), colnames(X))
  V
}

#' Least squares by QR decomposition.
#'
#' @param X design matrix; the first column is the intercept.
#' @param y response.
#' @return list: coef, resid, rank.
.ols <- function(X, y) {
  qrX <- qr(X)
  b <- qr.coef(qrX, y)
  list(coef = b, resid = as.numeric(y - X %*% b), rank = qrX$rank)
}

#' One-step PMM2: least squares of the pseudo-response on X.
#'
#' @param X design matrix; the first column is the intercept.
#' @param y response.
#' @return list: coef, vcov, mom (moments), s2, coef_ols, resid_ols.
pmm2_onestep <- function(X, y) {
  o   <- .ols(X, y)
  mom <- pmm2_moments(o$resid)
  b   <- qr.coef(qr(X), pmm2_pseudo(y, o$resid, mom))
  n <- nrow(X); p <- ncol(X)
  s2 <- sum(o$resid^2) / (n - p)
  list(coef = b, vcov = pmm2_vcov(X, s2, mom$g2), mom = mom, s2 = s2,
       coef_ols = o$coef, resid_ols = o$resid)
}

#' Fully iterated PMM2 (Newton iterations from least squares, step halving).
#' Returns the least-squares fit as well, so that both can be compared on the
#' same design.
#'
#' @param X design matrix; the first column is the intercept.
#' @param y response.
#' @param max_iter largest number of Newton iterations.
#' @param tol relative tolerance of the step.
#' @return list: coef, vcov, mom (moments), s2, converged, iterations, coef_ols,
#'   vcov_ols, resid_ols, resid.
pmm2_fit <- function(X, y, max_iter = 50L, tol = 1e-8) {
  X <- as.matrix(X); n <- nrow(X); p <- ncol(X)
  stopifnot(all(X[, 1] == 1))
  o   <- .ols(X, y)
  mom <- pmm2_moments(o$resid)
  s2  <- sum(o$resid^2) / (n - p)
  score <- function(b) {
    e <- as.numeric(y - X %*% b)
    list(U = crossprod(X, e - mom$a * (e^2 - mom$m2)), e = e)
  }
  XtX_R <- chol(crossprod(X))
  merit <- function(U) sum(backsolve(XtX_R, U, transpose = TRUE)^2)  # U'(X'X)^-1 U
  b <- o$coef; sc <- score(b); f <- merit(sc$U)
  converged <- FALSE; it <- 0L
  scale_b <- sqrt(mom$m2) / sqrt(n)
  if (mom$a != 0) {
    for (it in seq_len(max_iter)) {
      H <- crossprod(X, X * (1 - 2 * mom$a * sc$e))
      d <- tryCatch(solve(H, sc$U), error = function(err) NULL)
      if (is.null(d) || any(!is.finite(d))) break
      lam <- 1; ok <- FALSE
      for (h in 1:20) {
        b_new <- b + lam * as.numeric(d); sc_new <- score(b_new); f_new <- merit(sc_new$U)
        if (is.finite(f_new) && f_new <= f) { ok <- TRUE; break }
        lam <- lam / 2
      }
      if (!ok) break
      step <- sqrt(sum(backsolve(XtX_R, crossprod(X, X %*% (b_new - b)), transpose = TRUE)^2))
      b <- b_new; sc <- sc_new; f <- f_new
      if (step < tol * sqrt(n) * max(sqrt(mom$m2), .Machine$double.eps) ||
          f < (tol^2) * n * mom$m2) { converged <- TRUE; break }
    }
  } else converged <- TRUE
  names(b) <- colnames(X)
  list(coef = b, vcov = pmm2_vcov(X, s2, mom$g2), mom = mom, s2 = s2,
       converged = converged, iterations = it,
       coef_ols = o$coef, vcov_ols = s2 * chol2inv(XtX_R), resid_ols = o$resid,
       resid = sc$e)
}
