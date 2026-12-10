#!/usr/bin/env Rscript
# =============================================================================
# R/r1/summarise.R — tables with Monte Carlo standard errors from the stored
# replicate-level output of the revision's studies.
#
# Usage: Rscript --vanilla R/r1/summarise.R <a1|a3|a4_fixed|a4_select|a5> [dir ...]
# Writes <dir>/summary.csv (and <dir>/mixed_model.txt for a3 and a4_select);
# for a3 several directories (one per p) can be given and are pooled into the
# first one's parent as results/r1/a3_summary.csv.
# =============================================================================
source("R/r1/sim_common.R")
args <- commandArgs(trailingOnly = TRUE)
study <- args[1]
dirs <- if (length(args) >= 2) args[-1] else file.path("results/r1", study)
#' Stored replicates of a study without the failed ones.
#'
#' @param dir directory with reps.csv.gz.
#' @return data frame.
read_reps <- function(dir) {
  d <- utils::read.csv(gzfile(file.path(dir, "reps.csv.gz")), stringsAsFactors = FALSE)
  if ("error" %in% names(d)) {
    bad <- !is.na(d$error) & nzchar(d$error)
    if (any(bad)) {
      cat(sprintf("%s: %d failed replicate(s):\n", dir, sum(bad))); print(table(d$error[bad]))
      d <- d[!bad, ]
    }
    d$error <- NULL
  }
  d
}
set.seed(20261119)                                   # bootstrap of variance ratios

if (study == "a1") {
  d <- read_reps(dirs[1])
  nm <- c("b1", "b2", "b0", "fit2", "fitbar")
  rows <- list()
  for (law in unique(d$law)) for (n in sort(unique(d$n))) {
    s <- d[d$law == law & d$n == n, ]
    r <- data.frame(law = law, n = n, reps = nrow(s), g2_theory = ERR_LAWS[[law]]$g2,
                    g2_hat_mean = mean(s$g2_hat), no_root = mean(1 - s$converged))
    for (k in nm) {
      vr  <- mc_var_ratio(s[[paste0("pmm_", k)]], s[[paste0("ls_", k)]])
      vr1 <- mc_var_ratio(s[[paste0("pmm1_", k)]], s[[paste0("ls_", k)]])
      r[[paste0("vr_", k)]] <- vr[["est"]];   r[[paste0("vr_", k, "_se")]] <- vr[["se"]]
      r[[paste0("vr1_", k)]] <- vr1[["est"]]; r[[paste0("vr1_", k, "_se")]] <- vr1[["se"]]
      r[[paste0("bias_pmm_", k)]] <- mean(s[[paste0("pmm_", k)]])
      r[[paste0("bias_pmm_", k, "_se")]] <- stats::sd(s[[paste0("pmm_", k)]]) / sqrt(nrow(s))
      for (m in c("cov_ls_", "cov_pmm_", "cov_pmm1_", "covsub_pmm_")) {
        r[[paste0(m, k)]] <- mean(s[[paste0(m, k)]])
      }
    }
    rows[[length(rows) + 1L]] <- r
  }
  out <- do.call(rbind, rows)
  utils::write.csv(out, file.path(dirs[1], "summary.csv"), row.names = FALSE)
  show <- out[, c("law", "n", "g2_theory", "vr_b2", "vr_b2_se", "vr1_b2", "vr_b0", "vr_fit2",
                  "vr_fitbar", "cov_ls_b2", "cov_pmm_b2", "cov_pmm_fit2", "covsub_pmm_fit2",
                  "no_root")]
  print(format(show, digits = 3), row.names = FALSE)
}

#' Means and Monte Carlo standard errors of the selection metrics.
#'
#' @param d replicates.
#' @param by names of the columns that define a group.
#' @return data frame, one row per group.
sel_summary <- function(d, by) {
  meas <- c("tpr", "fdr", "f1", "tpr_fn", "fdr_fn", "f1_fn", "all_exact", "mse", "n_sel")
  key <- interaction(d[by], drop = TRUE, lex.order = TRUE)
  rows <- lapply(split(d, key), function(s) {
    r <- s[1, by, drop = FALSE]; r$reps <- nrow(s)
    for (m in meas) {
      v <- mc_mean(s[[m]])
      r[[m]] <- v[["est"]]; r[[paste0(m, "_se")]] <- v[["se"]]
    }
    for (m in intersect(c("rounds", "stable", "fallback", "mfp_stopped", "time"), names(s)))
      r[[m]] <- mean(s[[m]], na.rm = TRUE)
    r
  })
  do.call(rbind, rows)
}
#' Mixed-model comparison of the methods, written to a file.
#'
#' @param d replicates.
#' @param ref reference method.
#' @param file output file.
#' @return nothing of use.
mixed_models <- function(d, ref, file) {
  if (!requireNamespace("nlme", quietly = TRUE)) return(invisible(NULL))
  d$method <- stats::relevel(factor(d$method), ref = ref)
  d$setting <- interaction(d[intersect(c("law", "n", "p"), names(d))], drop = TRUE)
  d$dataset <- interaction(d$setting, d$rep, drop = TRUE)
  d$log_mse <- log(d$mse)
  sink(file)
  cat("Linear mixed models: measure ~ method, random intercepts for setting and for\n",
      "data set within setting; reference method: ", ref, ". Coefficients are differences\n",
      "from the reference (other method minus reference).\n", sep = "")
  for (m in c("f1", "f1_fn", "tpr", "fdr", "tpr_fn", "fdr_fn", "all_exact", "log_mse")) {
    fit <- tryCatch(nlme::lme(stats::as.formula(paste(m, "~ method")),
                              random = ~ 1 | setting/dataset,
                              data = d, na.action = stats::na.omit,
                              control = nlme::lmeControl(opt = "optim")),
                    error = function(e) NULL)
    cat("\n== ", m, " ==\n", sep = "")
    if (is.null(fit)) cat("model did not converge\n") else print(round(summary(fit)$tTable, 5))
  }
  sink()
}

if (study == "a3") {
  d <- do.call(rbind, lapply(dirs, read_reps))
  out <- sel_summary(d, c("p", "n", "law", "method"))
  dest <- if (length(dirs) > 1) dirname(dirs[1]) else dirs[1]
  utils::write.csv(out, file.path(dest, if (length(dirs) > 1) "a3_summary.csv" else "summary.csv"),
                   row.names = FALSE)
  mm_file <- if (length(dirs) > 1) "a3_mixed_model.txt" else "mixed_model.txt"
  mixed_models(d, "PMM-MFP", file.path(dest, mm_file))
  print(format(out[, c("p", "n", "law", "method", "reps", "tpr", "fdr", "f1", "tpr_fn", "fdr_fn",
                       "f1_fn", "all_exact", "mse")], digits = 3), row.names = FALSE)
}

if (study == "a4_select") {
  d <- read_reps(dirs[1])
  out <- sel_summary(d, c("n", "law", "method"))
  utils::write.csv(out, file.path(dirs[1], "summary.csv"), row.names = FALSE)
  mixed_models(d, "PMM-MFP (log y)", file.path(dirs[1], "mixed_model.txt"))
  print(format(out[, c("n", "law", "method", "reps", "tpr", "fdr", "f1", "tpr_fn", "fdr_fn",
                       "f1_fn", "all_exact", "mse")], digits = 3), row.names = FALSE)
}

if (study == "a4_fixed") {
  d <- read_reps(dirs[1])
  nm <- c("logx1", "invx3", "x5", "x6", "x8", "x8sq")
  rows <- list()
  for (law in unique(d$law)) for (n in sort(unique(d$n))) {
    s <- d[d$law == law & d$n == n, ]
    s <- s[stats::complete.cases(s[, paste0("ml_", nm)]), ]
    r <- data.frame(law = law, n = n, reps = nrow(s), g2_hat_mean = mean(s$g2_hat),
                    no_root = mean(1 - s$converged))
    ls_ml <- pmm_ml <- pmm_ls <- numeric(0)
    for (k in nm) {
      a <- mc_var_ratio(s[[paste0("ls_", k)]], s[[paste0("ml_", k)]])
      b <- mc_var_ratio(s[[paste0("pmm_", k)]], s[[paste0("ml_", k)]])
      r[[paste0("ls_ml_", k)]] <- a[["est"]];  r[[paste0("ls_ml_", k, "_se")]] <- a[["se"]]
      r[[paste0("pmm_ml_", k)]] <- b[["est"]]; r[[paste0("pmm_ml_", k, "_se")]] <- b[["se"]]
      ls_ml <- c(ls_ml, a[["est"]]); pmm_ml <- c(pmm_ml, b[["est"]])
    }
    r$ls_ml_mean <- mean(ls_ml); r$pmm_ml_mean <- mean(pmm_ml)
    rows[[length(rows) + 1L]] <- r
  }
  out <- do.call(rbind, rows)
  utils::write.csv(out, file.path(dirs[1], "summary.csv"), row.names = FALSE)
  print(format(out[, c("law", "n", "reps", "g2_hat_mean", "ls_ml_mean", "pmm_ml_mean",
                       "ls_ml_logx1", "pmm_ml_logx1", "pmm_ml_logx1_se", "no_root")], digits = 3),
        row.names = FALSE)
}

if (study == "a5") {
  d <- read_reps(dirs[1])
  rows <- list()
  for (law in unique(d$law)) for (n in sort(unique(d$n))) for (lam in sort(unique(d$lambda))) {
    s <- d[d$law == law & d$n == n & d$lambda == lam, ]
    rmse <- function(x) sqrt(mean(x^2))
    rows[[length(rows) + 1L]] <- data.frame(
      law = law, n = n, lambda = lam, reps = nrow(s),
      bias_ls = mean(s$ls), bias_ls_se = stats::sd(s$ls) / sqrt(nrow(s)),
      bias_pmm = mean(s$pmm), bias_pmm_se = stats::sd(s$pmm) / sqrt(nrow(s)),
      sd_ls = stats::sd(s$ls), sd_pmm = stats::sd(s$pmm),
      rmse_ls = rmse(s$ls), rmse_pmm = rmse(s$pmm),
      cov_ls = mean(s$cov_ls), cov_pmm = mean(s$cov_pmm),
      koenker_reject = mean(s$koenker_reject))
  }
  out <- do.call(rbind, rows)
  utils::write.csv(out, file.path(dirs[1], "summary.csv"), row.names = FALSE)
  print(format(out, digits = 3), row.names = FALSE)
}
