#!/usr/bin/env Rscript
# =============================================================================
# R/r1/pilot_variance2.R — second look of SPEC_variance_function.md, section 12:
# rule B'' (variance depending on the mean). The rule was committed before this
# script was written (track commit db43621).
#
# For the four data sets and three response scales of rule B:
#   mean      the standard MFP model (powers kept), weighted least squares;
#   variance  log sigma_i^2 = alpha_0 + theta log mu_i + w_i' alpha, every
#             covariate linearly, backward elimination at 5% over all terms,
#             the mean term included; the fitted mean updated in each round;
#   fit       pmm2_ls_fit(mean_term = TRUE) of R/r1/pmm2_ls.R.
# An analysis qualifies if
#   (a) MFP selects a nonlinear function for at least one covariate;
#   (b) diagnostic 1 does not reject at 5% (r^2 - 1 against the log of every
#       continuous covariate and the fitted mean);
#   (c) the median over slopes of the T2' variance ratio to weighted least
#       squares is at most 0.9;
#   (d) (b) and (c) still hold when the observation with the largest absolute
#       standardised residual is removed and the variance model, the weights
#       and the moments are fitted again (mean powers kept).
# If a fitted mean is not positive the widened model is not defined and the
# analysis does not qualify.
#
# Output: results/r1/pilot_variance2/pilot.csv, coefficients.csv
# Usage:  Rscript --vanilla R/r1/pilot_variance2.R [out = results/r1/pilot_variance2]
# =============================================================================
suppressMessages(library(mfp))
source("R/r1/pmm2_core.R"); source("R/r1/mfp_pmm.R"); source("R/r1/real_data.R")
source("R/r1/pmm2_ls.R")
args <- commandArgs(trailingOnly = TRUE)
out <- if (length(args) >= 1) args[1] else "results/r1/pilot_variance2"
dir.create(out, recursive = TRUE, showWarnings = FALSE)

#' Fit and diagnostics on some rows of an analysis.
#'
#' @param X,y design matrix and response.
#' @param d data frame with the covariates.
#' @param s element of load_sets().
#' @param rows rows to use.
#' @return list: defined; and, if TRUE, the fit f, the tests d1 and d2, standardised
#'   differences z, ratio_median, and the rule parts adequate and gain.
evaluate <- function(X, y, d, s, rows) {
  X <- X[rows, , drop = FALSE]; y <- y[rows]; d <- d[rows, , drop = FALSE]
  vars <- c(s$cont, s$bin)
  Wfull <- cbind("(Intercept)" = 1, as.matrix(d[, vars, drop = FALSE]))
  f <- pmm2_ls_fit(X, y, Wfull, mean_term = TRUE)
  if (!f$defined) return(list(defined = FALSE))
  pos <- s$cont[vapply(s$cont, function(v) all(d[[v]] > 0), NA)]
  extra <- cbind(log(as.matrix(d[, pos, drop = FALSE])), fitted = f$fitted_wls)
  d1 <- score_test(f$r^2 - 1, f$W, extra)             # variance model adequate
  d2 <- score_test(f$r^3, f$W, extra)                 # shape constant
  gap <- diag(f$vcov_wls) - diag(f$vcov)
  z <- ifelse(gap > 1e-8 * diag(f$vcov_wls), (f$coef - f$coef_wls) / sqrt(pmax(gap, 0)),
              NA_real_)
  has_slopes <- ncol(X) > 1
  list(defined = TRUE, f = f, d1 = d1, d2 = d2, z = z,
       ratio_median = if (has_slopes) stats::median(f$variance_ratio[-1]) else NA_real_,
       adequate = d1[["p"]] >= 0.05,
       gain = has_slopes && stats::median(f$variance_ratio[-1]) <= 0.9)
}

sets <- load_sets()
pilot <- list(); coefs <- list()
for (nm in names(sets)) for (sc in c("natural", "sqrt", "log")) {
  s <- sets[[nm]]; d <- s$d
  d$resp <- transform_y(d[[s$y]], sc)
  d <- d[is.finite(d$resp), ]
  vars <- c(s$cont, s$bin); y <- d$resp
  ls <- mfp_ls(mfp_formula("resp", s$cont, s$bin), d, vars)
  X <- ls$X
  sel <- ls$powers[vapply(ls$powers, length, 1L) > 0]
  n_nonlin <- sum(vapply(sel, function(p) !identical(as.numeric(p), 1), NA))
  qa <- n_nonlin >= 1

  ev <- evaluate(X, y, d, s, seq_len(nrow(d)))
  row <- data.frame(data = nm, scale = sc, n = nrow(d), n_selected = length(sel),
                    n_nonlinear = n_nonlin, defined = ev$defined, stringsAsFactors = FALSE)
  if (!ev$defined) {
    row <- cbind(row, theta_hat = NA, kappa_median = NA, g2_raw = NA, skewness_std = NA,
                 excess_kurtosis_std = NA, g2_std = NA, n_variance_terms = NA,
                 variance_terms = "(model not defined: a fitted mean is not positive)",
                 sd_ratio = NA, diag1_p = NA, diag2_p = NA, ratio_median = NA, ratio_min = NA,
                 ratio_max = NA, max_abs_z = NA, del_defined = NA, del_diag1_p = NA,
                 del_ratio_median = NA, rule_nonlinear = qa, rule_variance_adequate = FALSE,
                 rule_gain = FALSE, rule_stable = FALSE, qualifies = FALSE)
  } else {
    f <- ev$f; ratio <- f$variance_ratio; has_slopes <- ncol(X) > 1
    # (d): without the observation with the largest absolute standardised residual
    del <- evaluate(X, y, d, s, setdiff(seq_len(nrow(d)), which.max(abs(f$r))))
    qd <- del$defined && del$adequate && del$gain
    row <- cbind(row, theta_hat = f$theta, kappa_median = stats::median(f$kappa),
                 g2_raw = f$mom_raw$g2, skewness_std = f$mom$g3, excess_kurtosis_std = f$mom$g4,
                 g2_std = f$mom$g2, n_variance_terms = length(f$variance_terms),
                 variance_terms = if (length(f$variance_terms))
                   paste(f$variance_terms, collapse = "; ") else "(none)",
                 sd_ratio = max(f$sigma) / min(f$sigma),
                 diag1_p = ev$d1[["p"]], diag2_p = ev$d2[["p"]],
                 ratio_median = ev$ratio_median,
                 ratio_min = if (has_slopes) min(ratio[-1]) else NA_real_,
                 ratio_max = if (has_slopes) max(ratio[-1]) else NA_real_,
                 max_abs_z = if (any(is.finite(ev$z[-1]))) max(abs(ev$z[-1]), na.rm = TRUE)
                             else NA_real_,
                 del_defined = del$defined,
                 del_diag1_p = if (del$defined) del$d1[["p"]] else NA_real_,
                 del_ratio_median = if (del$defined) del$ratio_median else NA_real_,
                 rule_nonlinear = qa, rule_variance_adequate = ev$adequate,
                 rule_gain = ev$gain, rule_stable = qd,
                 qualifies = qa && ev$adequate && ev$gain && qd)
    coefs[[length(coefs) + 1L]] <- data.frame(
      data = nm, scale = sc, term = colnames(X), wls = as.numeric(f$coef_wls),
      se_wls = sqrt(diag(f$vcov_wls)), pmm = as.numeric(f$coef), se_pmm = sqrt(diag(f$vcov)),
      variance_ratio = as.numeric(ratio), z = as.numeric(ev$z), row.names = NULL,
      stringsAsFactors = FALSE)
  }
  row$model_mfp <- show_powers(ls$powers)
  pilot[[length(pilot) + 1L]] <- row
}
pilot <- do.call(rbind, pilot); coefs <- do.call(rbind, coefs)
utils::write.csv(pilot, file.path(out, "pilot.csv"), row.names = FALSE)
utils::write.csv(coefs, file.path(out, "coefficients.csv"), row.names = FALSE)
options(width = 220)
print(pilot[, c("data", "scale", "defined", "theta_hat", "kappa_median", "skewness_std",
                "g2_std", "n_variance_terms", "diag1_p", "ratio_median", "max_abs_z",
                "del_diag1_p", "del_ratio_median", "qualifies")], digits = 3, row.names = FALSE)
go <- any(pilot$qualifies & pilot$scale %in% c("natural", "log"))
cat(sprintf("\nRule B'': %d of %d analyses qualify; go (natural or log scale): %s\n",
            sum(pilot$qualifies), nrow(pilot), go))
