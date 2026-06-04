#!/usr/bin/env Rscript
# PMM-FP reproducibility driver for the standalone public supplement.
#
# Run from the repository root:
#   Rscript --vanilla run_all.R
#
# The default check regenerates manuscript tables and figures from stored
# summaries and public-data outputs. It does not rerun the complete Monte Carlo
# grid or the PBC estimator fit, both of which require the development PMM-FP
# estimator implementation.

script_file <- tryCatch(sys.frame(1)$ofile, error = function(e) NULL)
root <- if (!is.null(script_file) && nzchar(script_file)) {
    dirname(normalizePath(script_file, mustWork = FALSE))
} else {
    getwd()
}
root <- normalizePath(root, mustWork = TRUE)
setwd(root)

run_cmd <- function(label, args) {
    cat(label, "\n", sep = "")
    out <- system2("Rscript", c("--vanilla", args), stdout = TRUE, stderr = TRUE)
    status <- attr(out, "status")
    if (length(out)) cat(paste0("  ", out, "\n"), sep = "")
    ok <- is.null(status) || identical(status, 0L)
    if (!ok) stop(sprintf("%s failed with status %s", label, status), call. = FALSE)
}

require_file <- function(path) {
    if (!file.exists(path)) stop(sprintf("Required file not found: %s", path), call. = FALSE)
}

cat("=== PMM-FP public supplement check ===\n")
cat("Working directory:", getwd(), "\n\n")

dir.create("results/tables", recursive = TRUE, showWarnings = FALSE)
dir.create("results/figures", recursive = TRUE, showWarnings = FALSE)

require_file("data/mc_matched_summary.csv")
require_file("data/mc_headtohead_v2/summary.csv")
require_file("data/gbsg_20260522/predictions.csv")
require_file("data/gbsg_20260522/eda_residual_summary.csv")
require_file("results/tables/bootstrap_betas.csv")
require_file("results/tables/model_selection_freq.csv")
require_file("results/tables/tab_pbc.tex")
require_file("data/pbc_fixed_model/bootstrap_bili.csv")

run_cmd(
    "Step 1: regenerating original submission figures",
    c("R/make_submission_figures.R", "results/figures")
)

run_cmd(
    "Step 2: regenerating matched-basis Monte Carlo tables",
    c("R/build_matched_tables.R", "data/mc_matched_summary.csv", "results/tables")
)

run_cmd(
    "Step 3: regenerating BiomJ head-to-head tables and efficiency figure",
    c("R/build_headtohead.R", "data/mc_headtohead_v2/summary.csv", "results/tables")
)

cat("Step 4: checking stored PBC public-data artifacts\n")
cat("  Found: results/tables/tab_pbc.tex\n")
cat("  Found: data/pbc_fixed_model/bootstrap_bili.csv\n\n")

cat("Step 5: Lean build audit\n")
cat("  Stored audit: lean/audit/lake_build_log.txt\n")
cat("  To rerun Lean locally: PMM_FP_RUN_LEAN=1 Rscript --vanilla run_all.R\n")
if (identical(Sys.getenv("PMM_FP_RUN_LEAN"), "1")) {
    old_wd <- getwd()
    setwd(file.path(root, "lean"))
    lean_out <- tryCatch(
        system2("lake", "build", stdout = TRUE, stderr = TRUE),
        error = function(e) {
            out <- paste("lake build failed:", conditionMessage(e))
            attr(out, "status") <- 1L
            out
        }
    )
    status <- attr(lean_out, "status")
    writeLines(lean_out, file.path(root, "lean/audit/lake_build_log.txt"))
    setwd(old_wd)
    lean_ok <- is.null(status) || identical(status, 0L)
    cat(if (lean_ok) "  BUILD OK\n" else "  BUILD FAILED; see lean/audit/lake_build_log.txt\n")
    if (!lean_ok) quit(status = 1L)
} else {
    cat("  Skipped by default to avoid downloading Mathlib during quick checks.\n")
}
cat("\n")

writeLines(capture.output(sessionInfo()), "session_info.txt")
cat("Session info written to session_info.txt\n")
cat("=== Done ===\n")
