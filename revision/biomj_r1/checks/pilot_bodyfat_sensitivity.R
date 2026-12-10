#!/usr/bin/env Rscript
# =============================================================================
# revision/biomj_r1/checks/pilot_bodyfat_sensitivity.R
#
# A closer look at the one analysis that qualified under rule B' of
# SPEC_variance_function.md (body fat, log scale): what the skewness of the
# standardised residuals rests on. Exploratory, written after the pilot was
# run; it is not part of the rule and does not change its verdict.
#
# Usage (from the track root):
#   Rscript --vanilla revision/biomj_r1/checks/pilot_bodyfat_sensitivity.R
# Writes results/r1/pilot_variance/bodyfat_sensitivity.txt.
# =============================================================================
suppressMessages(library(mfp))
source("R/r1/pmm2_core.R"); source("R/r1/mfp_pmm.R"); source("R/r1/real_data.R")
source("R/r1/pmm2_ls.R")
sink("results/r1/pilot_variance/bodyfat_sensitivity.txt", split = TRUE)
# one line of output, vectors pasted with spaces, no trailing blank
say <- function(...) cat(paste(unlist(lapply(list(...), paste, collapse = " ")), collapse = " "),
                         "\n", sep = "")
s <- load_sets()$bodyfat; d <- s$d
say("siri: smallest values:", head(sort(d$siri), 6))
d$resp <- log(d$siri); d <- d[is.finite(d$resp), ]
vars <- s$cont
ls <- mfp_ls(mfp_formula("resp", s$cont, s$bin), d, vars)
say("model:", show_powers(ls$powers))
X <- ls$X; Wfull <- cbind("(Intercept)" = 1, as.matrix(d[, vars]))
f <- pmm2_ls_fit(X, d$resp, Wfull)
say("variance terms:", f$variance_terms)
o <- order(f$r)
say("most negative standardised residuals:", round(f$r[o[1:6]], 2))
say("  their siri values:", d$siri[o[1:6]])
say("most positive:", round(rev(f$r[o])[1:4], 2))
g2_drop <- function(k) {                      # g2 without the k most negative residuals
  keep <- setdiff(seq_along(f$r), o[seq_len(k)]); pmm2_moments(f$r[keep])$g2
}
say("g2 of standardised residuals, all:", round(f$mom$g2, 3),
    "| without the 1, 2, 3, 5 most negative:", round(sapply(c(1, 2, 3, 5), g2_drop), 3))
# refit without observations with siri below 3% (physiologically implausible values)
d2 <- d[d$siri >= 3, ]
ls2 <- mfp_ls(mfp_formula("resp", s$cont, s$bin), d2, vars)
f2 <- pmm2_ls_fit(ls2$X, d2$resp, cbind("(Intercept)" = 1, as.matrix(d2[, vars])))
say("refit with siri >= 3: n =", nrow(d2), "| model:", show_powers(ls2$powers),
    "| g2_std:", round(f2$mom$g2, 3), "| median ratio:", round(median(f2$variance_ratio[-1]), 3))
# nonparametric bootstrap of g2 of the standardised residuals (model and weights fixed)
set.seed(1); B <- 2000
bs <- replicate(B, pmm2_moments(sample(f$r, replace = TRUE))$g2)
say("bootstrap 95% interval for g2_std:", round(quantile(bs, c(.025, .975)), 3))
print(data.frame(term = colnames(X), wls = f$coef_wls, pmm = f$coef,
                 se_wls = sqrt(diag(f$vcov_wls)), ratio = f$variance_ratio),
      digits = 3, row.names = FALSE)
