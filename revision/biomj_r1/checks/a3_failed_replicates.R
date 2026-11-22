#!/usr/bin/env Rscript
# =============================================================================
# revision/biomj_r1/checks/a3_failed_replicates.R
#
# Study A3 drops a replicate for all three methods when the standard MFP fit
# stops with "No convergence within 20 iterations" (in the first run, when any
# call of mfp stopped; see amendment 3 of the protocol). This check regenerates
# every dropped replicate from its seed and records which call stopped: the
# standard MFP fit on y, or a round of PMM-MFP on the pseudo-response. If the
# standard fit is the one that stops, dropping the replicate cannot favour
# PMM-MFP.
#
# Usage (from the track root):
#   Rscript --vanilla revision/biomj_r1/checks/a3_failed_replicates.R [dir ...]
# Writes results/r1/a3_failed_replicates.csv.
# =============================================================================
suppressMessages(library(mfp))
source("R/r1/pmm2_core.R"); source("R/r1/mfp_pmm.R"); source("R/r1/sim_common.R")
dirs <- commandArgs(trailingOnly = TRUE)
if (!length(dirs)) dirs <- file.path("results/r1", c("a3_p10", "a3_p20", "a3_p50"))
SEED0 <- 20261103L                                   # as in R/r1/sim_a3_multivariable.R

msg <- function(expr) tryCatch({ force(expr); "" }, error = function(e) conditionMessage(e))
rows <- list()
for (dir in dirs) {
  d <- utils::read.csv(gzfile(file.path(dir, "reps.csv.gz")), stringsAsFactors = FALSE)
  bad <- d[!is.na(d$error) & nzchar(d$error), c("law", "n", "p", "rep")]
  # the cell index of the run: laws within sample sizes, one value of p per run
  cells <- expand.grid(law = names(ERR_LAWS), n = c(150L, 300L, 600L), p = unique(d$p),
                       stringsAsFactors = FALSE)
  for (i in seq_len(nrow(bad))) {
    b <- bad[i, ]
    cl <- which(cells$law == b$law & cells$n == b$n)
    set.seed(SEED0 + 100000L * cl + b$rep)
    dat <- mv_generate(b$n, b$p, b$law)
    vars <- setdiff(names(dat), "y")
    fm <- mfp_formula("y", attr(dat, "cont"), attr(dat, "bin"))
    ls <- NULL
    e_ls <- msg(ls <- mfp_ls(fm, dat, vars))
    e_pm <- if (is.null(ls)) NA_character_ else msg(pmm_mfp(fm, dat, vars, start = ls))
    rows[[length(rows) + 1L]] <- data.frame(
      b, stage = if (nzchar(e_ls)) "MFP on y" else if (nzchar(e_pm)) "PMM-MFP round"
                 else "not reproduced",
      message = if (nzchar(e_ls)) e_ls else e_pm, row.names = NULL)
  }
}
out <- do.call(rbind, rows)
utils::write.csv(out, "results/r1/a3_failed_replicates.csv", row.names = FALSE)
cat("dropped replicates by stage and p:\n"); print(table(stage = out$stage, p = out$p))
cat("\nby error law:\n"); print(table(stage = out$stage, law = out$law))
