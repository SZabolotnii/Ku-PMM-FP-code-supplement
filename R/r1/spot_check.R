#!/usr/bin/env Rscript
# =============================================================================
# R/r1/spot_check.R - recompute the first replicates of every setting of the
# simulation studies and compare them with the stored ones.
#
# Every replicate has its own seed, so the first replicates of a short run are
# the first replicates of the full run. The short runs are written to a
# temporary directory; the stored results are not touched.
#
# Usage (from the top directory):
#   Rscript --vanilla R/r1/spot_check.R [replicates = 2] [run ...]
# Runs: a1 a5 a3_p10 a3_p20 a3_p50 a4_fixed a4_select (default: all whose stored
# replicates are present). PMMFP_CORES sets the number of cores.
# Exit status 1 if a recomputed value differs from the stored one.
# =============================================================================
args <- commandArgs(trailingOnly = TRUE)
n_reps <- if (length(args) >= 1) as.integer(args[1]) else 2L

# arguments of the study scripts, as in revision/biomj_r1/run_all_r1.sh;
# %d is the number of replicates, %s the output directory
RUNS <- c(
  a1        = "R/r1/sim_a1_efficiency.R %d %s",
  a5        = "R/r1/sim_a5_heteroscedastic.R %d %s",
  a3_p10    = "R/r1/sim_a3_multivariable.R %d %s 10",
  a3_p20    = "R/r1/sim_a3_multivariable.R %d %s 20",
  a3_p50    = "R/r1/sim_a3_multivariable.R %d %s 50",
  a4_fixed  = "R/r1/sim_a4_glm.R fixed %d %s",
  a4_select = "R/r1/sim_a4_glm.R select %d %s"
)

#' Replicate-level output of a run.
#'
#' @param dir directory with reps.csv.gz.
#' @param last largest replicate number to keep.
#' @return data frame without the run time, which is not reproducible.
read_first <- function(dir, last) {
  d <- utils::read.csv(file.path(dir, "reps.csv.gz"), stringsAsFactors = FALSE)
  d <- d[d$rep <= last, setdiff(names(d), "time")]
  row.names(d) <- NULL
  d
}

#' Recompute the first replicates of one run and compare.
#'
#' @param run name of an element of RUNS.
#' @return TRUE if all values agree to a relative difference of 1e-8.
check_run <- function(run) {
  tmp <- tempfile(run)
  call_args <- strsplit(sprintf(RUNS[[run]], n_reps, tmp), " ")[[1]]
  status <- system2(file.path(R.home("bin"), "Rscript"), c("--vanilla", shQuote(call_args)),
                    stdout = FALSE)
  if (status != 0) return(FALSE)
  new <- read_first(tmp, n_reps)
  old <- read_first(file.path("results", "r1", run), n_reps)
  # columns that only record an error are absent when no replicate failed
  common <- intersect(names(old), names(new))
  only_one <- c(setdiff(names(old), common), setdiff(names(new), common))
  same <- identical(setdiff(only_one, "error"), character(0)) &&
    isTRUE(all.equal(old[common], new[common], tolerance = 1e-8))
  cat(sprintf("%-10s %5d rows recomputed: %s\n", run, nrow(new),
              if (same) "identical to the stored ones" else "DIFFERENT"))
  same
}

stored <- names(RUNS)[file.exists(file.path("results", "r1", names(RUNS), "reps.csv.gz"))]
runs <- if (length(args) >= 2) args[-1] else stored
stopifnot(runs %in% stored)
ok <- vapply(runs, check_run, NA)
if (!all(ok)) quit(status = 1)
