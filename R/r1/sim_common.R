# =============================================================================
# R/r1/sim_common.R
# Shared pieces of the revision's simulation studies: error laws, the
# multivariable data-generating mechanism, selection metrics, a parallel runner
# that stores replicate-level results, and Monte Carlo summaries.
# =============================================================================

# ---- error laws: mean 0, variance 1 ----------------------------------------
# g3, g4: skewness and excess kurtosis; g2 = 1 - g3^2 / (2 + g4).
ERR_LAWS <- list(
  normal  = list(label = "Normal",        g3 = 0, g4 = 0,
                 r = function(n) rnorm(n)),
  laplace = list(label = "Laplace",       g3 = 0, g4 = 3,
                 r = function(n) (rexp(n) - rexp(n)) / sqrt(2)),
  beta25  = list(label = "Beta(2,5)",     g3 = 0.5963, g4 = -0.12,
                 r = function(n) (rbeta(n, 2, 5) - 2 / 7) / sqrt(10 / 392)),
  gamma3  = list(label = "Gamma(3)",      g3 = 2 / sqrt(3), g4 = 2,
                 r = function(n) (rgamma(n, 3) - 3) / sqrt(3)),
  exp     = list(label = "Exponential",   g3 = 2, g4 = 6,
                 r = function(n) rexp(n) - 1),
  lnorm05 = list(label = "Log-normal(0.5)",
                 g3 = (exp(0.25) + 2) * sqrt(exp(0.25) - 1),
                 g4 = exp(1) + 2 * exp(0.75) + 3 * exp(0.5) - 6,
                 r = function(n) (rlnorm(n, 0, 0.5) - exp(0.125)) /
                                 sqrt((exp(0.25) - 1) * exp(0.25)))
)
for (.k in names(ERR_LAWS)) {
  ERR_LAWS[[.k]]$g2 <- with(ERR_LAWS[[.k]], 1 - g3^2 / (2 + g4))
}
rm(.k)

# ---- multivariable data-generating mechanism --------------------------------
# p covariates from a Gaussian copula with AR(1) correlation rho. Every fifth
# covariate is binary (probability 1/2); the others are uniform on [0.2, 4].
# Five covariates are active, whatever p:
#   x1  FP1, power 0 (log)       0.42 * log(x1)
#   x3  FP1, power -1            0.28 / x3
#   x5  binary                   0.40 * x5
#   x6  linear                   0.18 * x6
#   x8  FP2, powers (1, 2)       0.90 * x8 - 0.225 * x8^2   (maximum at x8 = 2)
MV_TRUTH <- list(x1 = 0, x3 = -1, x5 = 1, x6 = 1, x8 = c(1, 2))

#' Data set of the multivariable mechanism described above.
#'
#' @param n,p numbers of observations and of covariates.
#' @param law name of an element of ERR_LAWS.
#' @param rho autocorrelation of the copula.
#' @param sigma standard deviation of the errors.
#' @return data frame with x1 to xp and y; attributes mu (true mean), cont and bin.
mv_generate <- function(n, p, law, rho = 0.5, sigma = 1) {
  stopifnot(p >= 10)
  z <- matrix(rnorm(n * p), n, p)
  if (rho != 0) for (j in 2:p) z[, j] <- rho * z[, j - 1] + sqrt(1 - rho^2) * z[, j]
  X <- 0.2 + 3.8 * pnorm(z)
  bin <- seq(5, p, by = 5)
  X[, bin] <- (z[, bin] > 0) * 1
  colnames(X) <- paste0("x", seq_len(p))
  mu <- 0.42 * log(X[, 1]) + 0.28 / X[, 3] + 0.40 * X[, 5] + 0.18 * X[, 6] +
        0.90 * X[, 8] - 0.225 * X[, 8]^2
  d <- as.data.frame(X)
  d$y <- mu + sigma * ERR_LAWS[[law]]$r(n)
  attr(d, "mu") <- mu
  attr(d, "cont") <- setdiff(colnames(X), colnames(X)[bin])
  attr(d, "bin") <- colnames(X)[bin]
  d
}

# ---- selection metrics --------------------------------------------------------
# powers: named list over all covariates, numeric(0) = excluded.
# Covariate level: a selected covariate is a discovery, true if it is active.
# Function level: a selected covariate is a true discovery only if its selected
# powers equal the true ones.
#' Selection metrics described above.
#'
#' @param powers named list of the selected powers of all covariates.
#' @param truth named list of the true powers of the active covariates.
#' @return named vector: n_sel, tpr, fdr, f1, the same for exact functions (_fn), all_exact.
selection_metrics <- function(powers, truth = MV_TRUTH) {
  vars <- names(powers)
  sel <- vapply(powers, length, 1L) > 0
  act <- vars %in% names(truth)
  exact <- vapply(vars, function(v) v %in% names(truth) &&
                    isTRUE(all.equal(sort(powers[[v]]), sort(truth[[v]]))), NA)
  f1 <- function(tp, nsel, nact) if (nsel + nact > 0) 2 * tp / (nsel + nact) else NA_real_
  tp <- sum(sel & act); tpx <- sum(exact)
  c(n_sel = sum(sel),
    tpr = tp / sum(act), fdr = if (sum(sel) > 0) sum(sel & !act) / sum(sel) else 0,
    f1 = f1(tp, sum(sel), sum(act)),
    tpr_fn = tpx / sum(act), fdr_fn = if (sum(sel) > 0) (sum(sel) - tpx) / sum(sel) else 0,
    f1_fn = f1(tpx, sum(sel), sum(act)),
    all_exact = as.numeric(tpx == sum(act) && sum(sel) == sum(act)))
}

# ---- runner --------------------------------------------------------------------
# cells: data.frame of settings; one_rep(cell_row, rep) returns a data.frame.
# Every (cell, replicate) has its own seed = seed0 + 100000 * cell + rep, so any
# single replicate can be regenerated alone. Replicate-level output is written
# to <out_dir>/reps.csv.gz.
# The environment variable PMMFP_SEED_SHIFT (an integer, default 0) is added to
# seed0; it gives an independent repetition of a study, see R/r1/seed_check.R.
#' Run all replicates of all settings, as described above.
#'
#' @param cells data frame of settings.
#' @param reps replicates per setting.
#' @param one_rep function(cell, r) returning a data frame.
#' @param out_dir output directory.
#' @param seed0 first seed of the study.
#' @param cores number of cores.
#' @param block replicates per parallel job.
#' @return the replicates, invisibly; writes reps.csv.gz and run_info.txt.
run_cells <- function(cells, reps, one_rep, out_dir, seed0, cores = 1L, block = 100L) {
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  t0 <- proc.time()[["elapsed"]]
  seed0 <- seed0 + as.integer(Sys.getenv("PMMFP_SEED_SHIFT", "0"))
  # stack data frames whose columns may differ (a failed replicate has only "error")
  stack <- function(lst) {
    lst <- lst[!vapply(lst, is.null, NA)]
    if (!length(lst)) return(NULL)
    cols <- unique(unlist(lapply(lst, names)))
    do.call(rbind, lapply(lst, function(o) { o[setdiff(cols, names(o))] <- NA; o[cols] }))
  }
  one <- function(cl, r) {
    set.seed(seed0 + 100000L * cl + r)
    res <- tryCatch(one_rep(cells[cl, , drop = FALSE], r),
                    error = function(e) data.frame(error = conditionMessage(e)))
    if (is.null(res) || nrow(res) == 0) return(NULL)
    cbind(cells[rep(cl, nrow(res)), , drop = FALSE], rep = r, res, row.names = NULL)
  }
  # one job = one block of replicates of one cell, stacked inside the worker
  starts <- seq(1L, reps, by = block)
  jobs <- expand.grid(start = starts, cell = seq_len(nrow(cells)))
  jobs <- jobs[sample.int(nrow(jobs)), ]             # mix cheap and costly cells across workers
  worker <- function(i) {
    cl <- jobs$cell[i]; rr <- jobs$start[i]:min(jobs$start[i] + block - 1L, reps)
    stack(lapply(rr, function(r) one(cl, r)))
  }
  out <- if (cores > 1L) parallel::mclapply(seq_len(nrow(jobs)), worker, mc.cores = cores,
                                            mc.preschedule = FALSE)
         else lapply(seq_len(nrow(jobs)), worker)
  bad <- vapply(out, function(o) inherits(o, "try-error"), NA)
  if (any(bad)) warning(sum(bad), " block(s) failed in the worker")
  out <- stack(out[!bad])
  out <- out[order(out$rep), ]
  out <- out[order(match(do.call(paste, out[names(cells)]), do.call(paste, cells))), ]
  con <- gzfile(file.path(out_dir, "reps.csv.gz"), "w")
  utils::write.csv(out, con, row.names = FALSE); close(con)
  writeLines(c(sprintf("seed0: %d", seed0), sprintf("reps: %d", reps),
               sprintf("cells: %d", nrow(cells)),
               sprintf("elapsed_sec: %.0f", proc.time()[["elapsed"]] - t0),
               sprintf("cores: %d", cores), R.version.string,
               sprintf("mfp: %s", tryCatch(as.character(utils::packageVersion("mfp")),
                                           error = function(e) "not installed"))),
             file.path(out_dir, "run_info.txt"))
  invisible(out)
}

#' Monte Carlo mean with its standard error.
#'
#' @param x values of the replicates.
#' @return named vector: est, se, n.
mc_mean <- function(x) {
  x <- x[is.finite(x)]
  c(est = mean(x), se = stats::sd(x) / sqrt(length(x)), n = length(x))
}

#' Ratio of two variances (paired replicates) with a bootstrap standard error.
#'
#' @param num,den values of the replicates, paired.
#' @param B bootstrap samples.
#' @return named vector: est, se, n.
mc_var_ratio <- function(num, den, B = 500L) {
  ok <- is.finite(num) & is.finite(den); num <- num[ok]; den <- den[ok]
  est <- stats::var(num) / stats::var(den)
  n <- length(num)
  bs <- replicate(B, {
    i <- sample.int(n, n, replace = TRUE)
    stats::var(num[i]) / stats::var(den[i])
  })
  c(est = est, se = stats::sd(bs), n = n)
}

#' Number of cores: PMMFP_CORES if set, otherwise all.
#'
#' @return integer.
sim_cores <- function() {
  k <- suppressWarnings(as.integer(Sys.getenv("PMMFP_CORES", "")))
  if (is.na(k)) k <- suppressWarnings(parallel::detectCores())
  if (is.na(k) || k < 1L) 1L else max(1L, k)
}
