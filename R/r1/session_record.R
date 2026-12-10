#!/usr/bin/env Rscript
# =============================================================================
# R/r1/session_record.R - sessionInfo() with every package that a script of this
# supplement uses. EstemPMM is optional (one check, no result of the paper).
#
# Usage (from the top directory):
#   Rscript --vanilla R/r1/session_record.R > results/r1/session_info.txt
# =============================================================================
suppressPackageStartupMessages({
  library(mfp)
  library(MASS)
  library(nlme)
  library(survival)
  library(splines)
  library(parallel)
  if (requireNamespace("EstemPMM", quietly = TRUE)) library(EstemPMM)
})
print(sessionInfo())
