#!/usr/bin/env Rscript
# =============================================================================
# revision/biomj_r1/checks/pilot2_abalone_undefined.R
#
# Rule B'' declares the widened variance model "not defined" for an analysis
# when a fitted mean is not positive. That happened for Abalone on the natural
# scale. This script only describes why: how many fitted means of the MFP model
# are not positive, at the least-squares stage and after the first weighted
# refit, and which observations they are. It fits nothing beyond what the rule
# already fitted and does not change the verdict.
#
# Usage (from the track root):
#   Rscript --vanilla revision/biomj_r1/checks/pilot2_abalone_undefined.R
# Writes results/r1/pilot_variance2/abalone_natural_undefined.txt.
# =============================================================================
suppressMessages(library(mfp))
source("R/r1/pmm2_core.R"); source("R/r1/mfp_pmm.R"); source("R/r1/real_data.R")
source("R/r1/pmm2_ls.R")
sink("results/r1/pilot_variance2/abalone_natural_undefined.txt", split = TRUE)
say <- function(...) cat(paste(unlist(lapply(list(...), paste, collapse = " ")), collapse = " "),
                         "\n", sep = "")
s <- load_sets()$abalone; d <- s$d; d$resp <- d$rings
vars <- c(s$cont, s$bin)
ls <- mfp_ls(mfp_formula("resp", s$cont, s$bin), d, vars)
X <- ls$X; y <- d$resp
say("model:", show_powers(ls$powers))
f <- .ols(X, y); fit0 <- y - f$resid
say("least squares: fitted means not positive:", sum(fit0 <= 0), "of", length(y),
    "| smallest fitted means:", round(head(sort(fit0), 5), 3))
bad <- which(fit0 <= 0)
if (length(bad)) {
  say("those observations (rings, length, diameter, height, whole weight):")
  print(d[bad, c("rings", "length", "diameter", "height", "whole")], row.names = FALSE)
} else {
  Wk <- cbind("(Intercept)" = 1, log_mean = log(fit0), as.matrix(d[, vars]))
  vm <- variance_model(f$resid^2, Wk)
  f1 <- .wls(X, y, vm$s2)
  say("after the first weighted refit: fitted means not positive:", sum(f1$fitted <= 0),
      "| smallest:", round(head(sort(f1$fitted), 5), 3))
  bad <- which(f1$fitted <= 0)
  if (length(bad)) {
    say("those observations (rings, length, diameter, height, whole weight):")
    print(d[bad, c("rings", "length", "diameter", "height", "whole")], row.names = FALSE)
  }
}
say("smallest observations by length:")
print(head(d[order(d$length), c("rings", "length", "diameter", "height", "whole")], 4),
      row.names = FALSE)
