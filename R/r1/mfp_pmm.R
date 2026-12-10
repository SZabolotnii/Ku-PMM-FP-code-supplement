# =============================================================================
# R/r1/mfp_pmm.R
# Multivariable fractional polynomial (MFP) model building with the PMM2 score.
# Selection is done by the standard MFP backfitting algorithm of the R package
# mfp (function selection procedure with closed tests); the PMM2 score enters in
# two ways:
#
#   mfp_ls        standard MFP on y, least-squares coefficients       ("MFP")
#   mfp_refit     standard MFP on y, PMM2 coefficients on that model  ("MFP+PMM")
#   pmm_mfp       MFP run on the pseudo-response, repeated until the selected
#                 model is stable; PMM2 coefficients on the final model
#                 ("PMM-MFP")
#
# Requires: mfp, and R/r1/pmm2_core.R sourced.
# =============================================================================

#' Formula with an fp() term (4 df, i.e. up to FP2) for every continuous
#' covariate and a linear term for every binary one.
#'
#' @param response name of the response.
#' @param cont,bin names of the continuous and of the binary covariates.
#' @param df degrees of freedom of an fp() term.
#' @return formula.
mfp_formula <- function(response, cont, bin = character(0), df = 4) {
  rhs <- c(sprintf("fp(%s, df = %d)", cont, df), bin)
  stats::as.formula(paste(response, "~", paste(rhs, collapse = " + ")))
}

#' Selected powers as a named list: numeric(0) = covariate excluded.
#'
#' @param fit result of mfp::mfp().
#' @param vars names of all candidate covariates.
#' @return named list of numeric vectors.
.mfp_powers <- function(fit, vars) {
  pw <- fit$powers
  out <- stats::setNames(vector("list", length(vars)), vars)
  for (v in vars) {
    out[[v]] <- if (v %in% rownames(pw)) sort(as.numeric(stats::na.omit(pw[v, ]))) else numeric(0)
  }
  out
}

#' Design matrix of the model selected by mfp.
#'
#' @param fit result of mfp::mfp().
#' @param n expected number of rows.
#' @return matrix; the first column is the intercept.
.mfp_design <- function(fit, n) {
  X <- stats::model.matrix(fit$fit)
  if (is.null(X) || nrow(X) != n) stop("mfp returned no usable design matrix")
  if (colnames(X)[1] != "(Intercept)") stop("design matrix has no leading intercept")
  X
}

#' Standard MFP for a Gaussian response.
#'
#' @param formula formula of mfp_formula().
#' @param data data frame.
#' @param select,alpha nominal levels of MFP for covariates and for functions.
#' @return object of class mfp.
.run_mfp <- function(formula, data, select, alpha) {
  mfp::mfp(formula, data = data, family = stats::gaussian(),
           select = select, alpha = alpha, verbose = FALSE)
}

#' Standard MFP with least-squares coefficients.
#'
#' @param formula formula of mfp_formula().
#' @param data data frame.
#' @param vars names of all candidate covariates.
#' @param select,alpha nominal levels of MFP for covariates and for functions.
#' @return list: powers, X (design of the selected model), fit (the mfp object).
mfp_ls <- function(formula, data, vars, select = 0.05, alpha = 0.05) {
  fit <- .run_mfp(formula, data, select, alpha)
  X <- .mfp_design(fit, nrow(data))
  list(powers = .mfp_powers(fit, vars), X = X, fit = fit)
}

#' PMM2 on a given design; falls back to the one-step estimator when the
#' quadratic estimating equation has no root within reach of the Newton search.
#'
#' @param X design matrix; the first column is the intercept.
#' @param y response.
#' @return list: coef, fitted, vcov, mom (moments), converged, fallback (one-step used).
pmm2_on_design <- function(X, y) {
  if (ncol(X) == 1L) {                       # intercept only: nothing to gain
    b <- mean(y); e <- y - b
    return(list(coef = stats::setNames(b, colnames(X)), fitted = rep(b, length(y)),
                vcov = matrix(stats::var(y) / length(y), 1, 1), mom = pmm2_moments(e),
                converged = TRUE, fallback = FALSE))
  }
  f <- pmm2_fit(X, y)
  fb <- !isTRUE(f$converged)
  if (fb) { o <- pmm2_onestep(X, y); f$coef <- o$coef; f$vcov <- o$vcov }
  list(coef = f$coef, fitted = as.numeric(X %*% f$coef), vcov = f$vcov, mom = f$mom,
       converged = isTRUE(f$converged), fallback = fb)
}

#' MFP selection on y, PMM2 coefficients on the selected model.
#'
#' @param ls result of mfp_ls().
#' @return list: coef, fitted, vcov, mom (moments), converged, fallback (one-step used),
#'   powers, X.
mfp_refit <- function(ls) {
  y <- ls$fit$y
  c(pmm2_on_design(ls$X, y), list(powers = ls$powers, X = ls$X))
}

#' PMM-MFP: MFP on the pseudo-response.
#' The pseudo-response is y - a (e^2 - m2) with e the least-squares residuals of
#' the currently selected model; it has the mean of y and, for slopes, noise
#' variance g2 * sigma^2. Selection is repeated on the updated pseudo-response
#' until the selected powers stop changing (at most max_outer rounds).
#' If the backfitting of mfp does not converge in a round, the model of the
#' previous round is kept (in the first round: the standard MFP model) and the
#' fit is flagged in `mfp_stopped`.
#'
#' @param formula formula of mfp_formula().
#' @param data data frame.
#' @param vars names of all candidate covariates.
#' @param select,alpha nominal levels of MFP for covariates and for functions.
#' @param max_outer largest number of rounds.
#' @param start result of mfp_ls() on the same data, if already available.
#' @return list: coef, fitted, vcov, mom (moments), converged, fallback (one-step used),
#'   powers, X, rounds, stable, mfp_stopped.
pmm_mfp <- function(formula, data, vars, select = 0.05, alpha = 0.05,
                    max_outer = 4L, start = NULL) {
  resp <- all.vars(formula)[1]
  y <- data[[resp]]
  cur <- if (is.null(start)) mfp_ls(formula, data, vars, select, alpha) else start
  rounds <- 0L; stable <- FALSE; stopped <- FALSE
  work <- data
  for (k in seq_len(max_outer)) {
    e <- if (ncol(cur$X) > 1L) .ols(cur$X, y)$resid else y - mean(y)
    work[[resp]] <- pmm2_pseudo(y, e)
    nxt_fit <- tryCatch(.run_mfp(formula, work, select, alpha), error = function(err) NULL)
    rounds <- k
    if (is.null(nxt_fit)) { stopped <- TRUE; break }
    nxt <- list(powers = .mfp_powers(nxt_fit, vars), X = .mfp_design(nxt_fit, nrow(data)))
    same <- identical(nxt$powers, cur$powers)
    cur <- nxt
    if (same) { stable <- TRUE; break }
  }
  c(pmm2_on_design(cur$X, y), list(powers = cur$powers, X = cur$X, rounds = rounds,
                                   stable = stable, mfp_stopped = stopped))
}
