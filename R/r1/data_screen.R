#!/usr/bin/env Rscript
# =============================================================================
# R/r1/data_screen.R — real data: screening rule of PROTOCOL.md, section B
#
# For four data sets and three response scales: standard MFP fit, least-squares
# residual skewness, kurtosis and g2, Koenker's studentised Breusch-Pagan test
# on the selected regressors, and the three-part qualification rule. Then, for
# every analysis, the PMM2 fit on the MFP-selected model and the PMM-MFP model,
# with the difference between PMM2 and least-squares slopes in units of the
# standard error that difference has under the location-shift assumption.
#
# Output: results/r1/data_screen/screen.csv, coefficients.csv
# Usage:  Rscript --vanilla R/r1/data_screen.R [out = results/r1/data_screen]
# =============================================================================
suppressMessages(library(mfp))
source("R/r1/pmm2_core.R"); source("R/r1/mfp_pmm.R"); source("R/r1/real_data.R")
args <- commandArgs(trailingOnly = TRUE)
out <- if (length(args) >= 1) args[1] else "results/r1/data_screen"
dir.create(out, recursive = TRUE, showWarnings = FALSE)

#' Koenker's studentised Breusch-Pagan test.
#'
#' @param X design matrix.
#' @param e least-squares residuals.
#' @return named vector: stat, df, p.
koenker <- function(X, e) {
  u <- e^2; fit <- .ols(X, u)
  r2 <- 1 - sum(fit$resid^2) / sum((u - mean(u))^2)
  stat <- nrow(X) * r2
  c(stat = stat, df = ncol(X) - 1, p = stats::pchisq(stat, ncol(X) - 1, lower.tail = FALSE))
}

sets <- load_sets()
screen <- list(); coefs <- list()
for (nm in names(sets)) for (sc in c("natural", "sqrt", "log")) {
  s <- sets[[nm]]; d <- s$d
  d$resp <- transform_y(d[[s$y]], sc)
  d <- d[is.finite(d$resp), ]
  vars <- c(s$cont, s$bin)
  fm <- mfp_formula("resp", s$cont, s$bin)
  ls <- mfp_ls(fm, d, vars)
  e  <- as.numeric(resid(ls$fit)); mom <- pmm2_moments(e)
  kb <- koenker(ls$X, e)
  sel <- ls$powers[vapply(ls$powers, length, 1L) > 0]
  n_nonlin <- sum(vapply(sel, function(p) !identical(as.numeric(p), 1), NA))
  q1 <- n_nonlin >= 1; q2 <- mom$g2 < 0.9; q3 <- kb[["p"]] >= 0.05
  rf <- mfp_refit(ls)
  pm <- pmm_mfp(fm, d, vars, start = ls)
  # difference PMM2 - LS on the MFP-selected model, in units of its null SE
  b_ls <- coef(ls$fit); se_ls <- sqrt(diag(stats::vcov(ls$fit)))
  se_pmm <- sqrt(diag(rf$vcov))
  zdiff <- (rf$coef - b_ls) / (sqrt(max(1 - mom$g2, 1e-12)) * se_ls)
  screen[[length(screen) + 1L]] <- data.frame(
    data = nm, scale = sc, n = nrow(d), n_covariates = length(vars),
    n_selected = length(sel), n_nonlinear = n_nonlin,
    skewness = mom$g3, excess_kurtosis = mom$g4, g2 = mom$g2,
    koenker_stat = kb[["stat"]], koenker_df = kb[["df"]], koenker_p = kb[["p"]],
    rule_nonlinear = q1, rule_skew = q2, rule_variance = q3, qualifies = q1 && q2 && q3,
    max_abs_zdiff = if (length(zdiff) > 1) max(abs(zdiff[-1])) else NA_real_,
    pmm_converged = rf$converged,
    model_mfp = show_powers(ls$powers), model_pmm_mfp = show_powers(pm$powers),
    same_model = identical(ls$powers, pm$powers), stringsAsFactors = FALSE)
  coefs[[length(coefs) + 1L]] <- data.frame(
    data = nm, scale = sc, term = names(b_ls), ls = as.numeric(b_ls), se_ls = se_ls,
    pmm = as.numeric(rf$coef), se_pmm = se_pmm, zdiff = as.numeric(zdiff),
    row.names = NULL, stringsAsFactors = FALSE)
}
screen <- do.call(rbind, screen); coefs <- do.call(rbind, coefs)
utils::write.csv(screen, file.path(out, "screen.csv"), row.names = FALSE)
utils::write.csv(coefs, file.path(out, "coefficients.csv"), row.names = FALSE)
print(screen[, c("data", "scale", "n", "n_selected", "n_nonlinear", "skewness", "g2",
                 "koenker_p", "qualifies", "max_abs_zdiff", "same_model")],
      digits = 3, row.names = FALSE)
