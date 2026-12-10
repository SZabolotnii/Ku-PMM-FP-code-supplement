#!/usr/bin/env Rscript
# =============================================================================
# R/r1/seed_check.R - do the conclusions depend on the seeds?
#
# Compares the summaries of the paper (results/r1) with those of an independent
# repetition of the four studies with other seeds (results/r1/seed_check). The
# repetition is made by revision/biomj_r1/run_seed_check.sh.
#
# For every quantity: the largest difference between the two runs in units of
# its Monte Carlo standard error, the share of settings beyond 1.96, and the
# number of settings in which the order of two methods is reversed although the
# paper's run separates them by more than 3 standard errors.
#
# Output: results/r1/seed_check/seed_check.csv
# Usage (from the top directory):  Rscript --vanilla R/r1/seed_check.R
# =============================================================================
PAPER <- file.path("results", "r1")
OTHER <- file.path("results", "r1", "seed_check")

#' Pair the rows of a summary file from both runs.
#'
#' @param file path of the summary below PAPER and OTHER.
#' @param by   names of the columns that identify a setting.
#' @return merged data frame, columns of the paper's run with suffix .p, of the
#'   repetition with suffix .o.
pair_runs <- function(file, by) {
  merge(utils::read.csv(file.path(PAPER, file)), utils::read.csv(file.path(OTHER, file)),
        by = by, suffixes = c(".p", ".o"))
}

#' Compare one quantity between the runs.
#'
#' @param study label of the study.
#' @param value name of the estimate.
#' @param se_p,se_o standard errors of the estimate in the two runs.
#' @param p,o   the estimates in the two runs.
#' @return one-row data frame.
compare <- function(study, value, p, o, se_p, se_o) {
  z <- (p - o) / sqrt(se_p^2 + se_o^2)
  z <- z[is.finite(z)]
  data.frame(study = study, quantity = value, settings = length(z),
             max_abs_difference = max(abs(p - o)), max_abs_z = max(abs(z)),
             share_beyond_1.96 = mean(abs(z) > 1.96))
}

#' Standard error of a proportion.
#'
#' @param x proportion.
#' @param n number of data sets.
prop_se <- function(x, n) sqrt(x * (1 - x) / n)

#' Settings in which the order of two methods is reversed in the repetition.
#'
#' @param d       result of pair_runs() with one row per setting and method.
#' @param by      columns that identify a setting.
#' @param measure name of the measure; <measure>_se is its standard error.
#' @param a,b     the two methods.
#' @return named vector: settings in which the paper's run separates the methods
#'   by more than 3 standard errors, and reversals among them.
reversals <- function(d, by, measure, a, b) {
  m <- merge(d[d$method == a, ], d[d$method == b, ], by = by, suffixes = c("_a", "_b"))
  get <- function(run, side, se = "") m[[paste0(measure, se, ".", run, "_", side)]]
  dp <- get("p", "a") - get("p", "b")
  do <- get("o", "a") - get("o", "b")
  clear <- abs(dp) > 3 * sqrt(get("p", "a", "_se")^2 + get("p", "b", "_se")^2)
  c(separated = sum(clear), reversed = sum(clear & sign(dp) != sign(do)))
}

rows <- list()
add <- function(x) rows[[length(rows) + 1L]] <<- x

s1 <- pair_runs(file.path("a1", "summary.csv"), c("law", "n"))
for (v in c("vr_b1", "vr_b2", "vr_fit2", "vr_fitbar")) {
  add(compare("Study 1", v, s1[[paste0(v, ".p")]], s1[[paste0(v, ".o")]],
              s1[[paste0(v, "_se.p")]], s1[[paste0(v, "_se.o")]]))
}
for (v in c("cov_ls_b2", "cov_pmm_b2", "cov_pmm_fit2", "covsub_pmm_fit2")) {
  p <- s1[[paste0(v, ".p")]]; o <- s1[[paste0(v, ".o")]]
  add(compare("Study 1", v, p, o, prop_se(p, s1$reps.p), prop_se(o, s1$reps.o)))
}

s2 <- pair_runs(file.path("a5", "summary.csv"), c("law", "n", "lambda"))
for (v in c("bias_ls", "bias_pmm")) {
  add(compare("Study 2", v, s2[[paste0(v, ".p")]], s2[[paste0(v, ".o")]],
              s2[[paste0(v, "_se.p")]], s2[[paste0(v, "_se.o")]]))
}
for (v in c("cov_ls", "cov_pmm", "koenker_reject")) {
  p <- s2[[paste0(v, ".p")]]; o <- s2[[paste0(v, ".o")]]
  add(compare("Study 2", v, p, o, prop_se(p, s2$reps.p), prop_se(o, s2$reps.o)))
}

s3 <- pair_runs("a3_summary.csv", c("p", "n", "law", "method"))
s4 <- pair_runs(file.path("a4_select", "summary.csv"), c("n", "law", "method"))
for (v in c("tpr", "fdr", "tpr_fn", "fdr_fn", "mse")) {
  add(compare("Study 3", v, s3[[paste0(v, ".p")]], s3[[paste0(v, ".o")]],
              s3[[paste0(v, "_se.p")]], s3[[paste0(v, "_se.o")]]))
  add(compare("Study 4, selection", v, s4[[paste0(v, ".p")]], s4[[paste0(v, ".o")]],
              s4[[paste0(v, "_se.p")]], s4[[paste0(v, "_se.o")]]))
}

s4f <- pair_runs(file.path("a4_fixed", "summary.csv"), c("law", "n"))
for (v in c("ls_ml_logx1", "pmm_ml_logx1", "ls_ml_x8", "pmm_ml_x8")) {
  add(compare("Study 4, true model", v, s4f[[paste0(v, ".p")]], s4f[[paste0(v, ".o")]],
              s4f[[paste0(v, "_se.p")]], s4f[[paste0(v, "_se.o")]]))
}

out <- do.call(rbind, rows)
utils::write.csv(out, file.path(OTHER, "seed_check.csv"), row.names = FALSE)
print(out, digits = 3, row.names = FALSE)

cat("\nOrder of the methods, settings separated by more than 3 standard errors in the paper:\n")
show <- function(label, r) {
  cat(sprintf("%-58s %3d separated, %d reversed\n", label, r[["separated"]], r[["reversed"]]))
}
for (v in c("tpr", "fdr", "tpr_fn", "mse")) {
  show(paste("Study 3, PMM-MFP against MFP,", v),
       reversals(s3, c("p", "n", "law"), v, "PMM-MFP", "MFP"))
  show(paste("Study 4, PMM-MFP against MFP on the log scale,", v),
       reversals(s4, c("n", "law"), v, "PMM-MFP (log y)", "MFP (log y)"))
  show(paste("Study 4, PMM-MFP against the Gamma model,", v),
       reversals(s4, c("n", "law"), v, "PMM-MFP (log y)", "GLM-MFP (scaled deviance)"))
}
