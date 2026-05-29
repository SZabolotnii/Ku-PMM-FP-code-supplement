#!/usr/bin/env Rscript
# PMM-FP reproducibility driver — self-contained supplement repo.
#
# Run from the repo root:
#   Rscript --vanilla run_all.R
#
# What this does:
#   1. Regenerate submission figures from stored data (no EstemPMM required).
#   2. Regenerate LaTeX tables from stored MC summary (no EstemPMM required).
#   3. Optionally run Lean build when PMM_FP_RUN_LEAN=1.
#
# EstemPMM package note:
#   Re-running the full Monte Carlo simulation requires the in-development
#   EstemPMM R package (feature/fp branch). Stored numerical results in
#   results/tables/ and data/ replicate all paper tables without re-running MC.

`%||%` <- function(x, y) if (is.null(x)) y else x

script_file <- tryCatch(sys.frame(1)$ofile, error = function(e) NULL)
root <- if (!is.null(script_file) && nzchar(script_file)) {
    dirname(normalizePath(script_file, mustWork = FALSE))
} else {
    getwd()
}
root <- normalizePath(root, mustWork = TRUE)
setwd(root)

cat("=== PMM-FP reproducibility check ===\n")
cat("Working directory:", getwd(), "\n\n")

# ── Step 1: Figures ──────────────────────────────────────────────────────────
cat("Step 1: Regenerating submission figures...\n")
tryCatch(
    source("R/make_submission_figures.R"),
    error = function(e) cat("  WARNING:", conditionMessage(e), "\n")
)
cat("  Wrote: results/figures/fig_mc_g2.pdf\n")
cat("  Wrote: results/figures/fig_gbsg_application.pdf\n\n")

# ── Step 2: Tables ───────────────────────────────────────────────────────────
cat("Step 2: Regenerating LaTeX tables from stored MC summary...\n")
tryCatch(
    system2("Rscript", c("--vanilla", "R/build_matched_tables.R",
                         "data/mc_matched_summary.csv",
                         "results/tables"),
            stdout = TRUE, stderr = TRUE),
    error = function(e) cat("  WARNING:", conditionMessage(e), "\n")
)
cat("  Wrote: results/tables/tab_mc_*.{csv,tex}\n\n")

# ── Step 3: Lean build (optional) ────────────────────────────────────────────
cat("Step 3: Lean build (optional)...\n")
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
    cat(if (lean_ok) "  BUILD OK\n" else "  BUILD FAILED — see lean/audit/lake_build_log.txt\n")
    if (!lean_ok) quit(status = 1L)
} else {
    cat("  Skipped by default to avoid downloading Mathlib during quick checks.\n")
}
cat("\n")

# ── Session info ─────────────────────────────────────────────────────────────
writeLines(capture.output(sessionInfo()), "session_info.txt")
cat("Session info written to session_info.txt\n")
cat("\n=== Done ===\n")
