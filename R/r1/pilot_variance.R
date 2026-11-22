#!/usr/bin/env Rscript
# =============================================================================
# R/r1/pilot_variance.R — phase 0 of SPEC_variance_function.md: rule B'
#
# For the four data sets and three response scales of rule B:
#   mean      the standard MFP model (powers kept), fitted by weighted least
#             squares;
#   variance  log sigma_i^2 = w_i' alpha, every covariate entered linearly,
#             Gamma GLM (log link) for the squared residuals, backward
#             elimination at 5%;
#   fit       pmm2_ls_fit() of R/r1/pmm2_ls.R: least squares -> variance model
#             -> weighted least squares, twice; moments of the standardised
#             residuals; one scoring step of the joint equations.
# Rule B' (fixed in the specification before this script was written):
#   (a) MFP selects a nonlinear function for at least one covariate;
#   (b) diagnostic 1 does not reject at 5%: studentised score test of r^2 - 1
#       against the log of every continuous covariate and the fitted mean;
#   (c) the median over slope coefficients of the variance ratio
#       PMM2 / weighted least squares implied by T2 of the specification is at
#       most 0.9.
# Reported for every analysis, qualified or not: g2 before and after
# standardisation, the variance regressors, diagnostics 1-3, the ratios.
# Diagnostic 3 is the difference between the PMM2 and the weighted least-squares
# slope divided by sqrt(Var_WLS - Var_PMM2), its standard error under the model.
#
# Output: results/r1/pilot_variance/pilot.csv, coefficients.csv
# Usage:  Rscript --vanilla R/r1/pilot_variance.R [out = results/r1/pilot_variance]
# =============================================================================
suppressMessages(library(mfp))
source("R/r1/pmm2_core.R"); source("R/r1/mfp_pmm.R"); source("R/r1/real_data.R")
source("R/r1/pmm2_ls.R")
args <- commandArgs(trailingOnly = TRUE)
out <- if (length(args) >= 1) args[1] else "results/r1/pilot_variance"
dir.create(out, recursive = TRUE, showWarnings = FALSE)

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

  Wfull <- cbind("(Intercept)" = 1, as.matrix(d[, vars, drop = FALSE]))
  f <- pmm2_ls_fit(X, y, Wfull)
  r <- f$r; ratio <- f$variance_ratio

  pos <- s$cont[vapply(s$cont, function(v) all(d[[v]] > 0), NA)]
  extra <- cbind(log(as.matrix(d[, pos, drop = FALSE])), fitted = f$fitted_wls)
  d1 <- score_test(r^2 - 1, f$W, extra)               # variance model adequate
  d2 <- score_test(r^3, f$W, extra)                   # shape constant
  gap <- diag(f$vcov_wls) - diag(f$vcov)
  z <- ifelse(gap > 1e-8 * diag(f$vcov_wls), (f$coef - f$coef_wls) / sqrt(pmax(gap, 0)),
              NA_real_)

  has_slopes <- ncol(X) > 1
  qa <- n_nonlin >= 1; qb <- d1[["p"]] >= 0.05
  qc <- has_slopes && stats::median(ratio[-1]) <= 0.9
  pilot[[length(pilot) + 1L]] <- data.frame(
    data = nm, scale = sc, n = nrow(d), n_selected = length(sel), n_nonlinear = n_nonlin,
    g2_raw = f$mom_raw$g2, skewness_std = f$mom$g3, excess_kurtosis_std = f$mom$g4,
    g2_std = f$mom$g2, n_variance_terms = length(f$variance_terms),
    variance_terms = if (length(f$variance_terms)) paste(f$variance_terms, collapse = "; ")
                     else "(none)",
    sd_ratio = max(f$sigma) / min(f$sigma),
    diag1_stat = d1[["stat"]], diag1_df = d1[["df"]], diag1_p = d1[["p"]],
    diag2_stat = d2[["stat"]], diag2_df = d2[["df"]], diag2_p = d2[["p"]],
    ratio_median = if (has_slopes) stats::median(ratio[-1]) else NA_real_,
    ratio_min = if (has_slopes) min(ratio[-1]) else NA_real_,
    ratio_max = if (has_slopes) max(ratio[-1]) else NA_real_,
    max_abs_z = if (any(is.finite(z[-1]))) max(abs(z[-1]), na.rm = TRUE) else NA_real_,
    rule_nonlinear = qa, rule_variance_adequate = qb, rule_gain = qc,
    qualifies = qa && qb && qc,
    model_mfp = show_powers(ls$powers), stringsAsFactors = FALSE)
  coefs[[length(coefs) + 1L]] <- data.frame(
    data = nm, scale = sc, term = colnames(X), wls = as.numeric(f$coef_wls),
    se_wls = sqrt(diag(f$vcov_wls)), pmm = as.numeric(f$coef), se_pmm = sqrt(diag(f$vcov)),
    variance_ratio = as.numeric(ratio), z = as.numeric(z), row.names = NULL,
    stringsAsFactors = FALSE)
}
pilot <- do.call(rbind, pilot); coefs <- do.call(rbind, coefs)
utils::write.csv(pilot, file.path(out, "pilot.csv"), row.names = FALSE)
utils::write.csv(coefs, file.path(out, "coefficients.csv"), row.names = FALSE)
options(width = 200)
print(pilot[, c("data", "scale", "n", "n_nonlinear", "g2_raw", "g2_std", "n_variance_terms",
                "sd_ratio", "diag1_p", "diag2_p", "ratio_median", "ratio_min", "max_abs_z",
                "qualifies")], digits = 3, row.names = FALSE)
go <- any(pilot$qualifies & pilot$scale %in% c("natural", "log"))
cat(sprintf("\nRule B': %d of %d analyses qualify; go (natural or log scale): %s\n",
            sum(pilot$qualifies), nrow(pilot), go))
