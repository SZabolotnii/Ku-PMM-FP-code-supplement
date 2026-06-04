#!/usr/bin/env Rscript
# =============================================================================
# R/build_headtohead.R
# Applied head-to-head deliverables for the Biometrical Journal version:
#   tab_headtohead.tex   PMM-FP vs OLS-FP slope efficiency (robust g2) + mfp
#                        prediction baseline at the reference dose x* = 2.
#   tab_when_to_use.tex  practitioner guidance by residual shape.
#   fig_efficiency_vs_n.pdf  robust g2 (PMM-FP / OLS-FP) vs n, per error law.
#
# Reads the matched-basis MC summary produced by mc_harness_matched.R (which now
# carries g2_robust_coef2 and pred_are_robust). The clean efficiency comparison
# is PMM-FP vs OLS-FP on the *same* FP model; mfp selects its own basis, so it
# enters only on the basis-agnostic prediction estimand yhat(x*).
#
# Usage: Rscript R/build_headtohead.R [summary.csv] [out_dir]
# =============================================================================

args    <- commandArgs(trailingOnly = TRUE)
in_csv  <- if (length(args) >= 1) args[1] else "data/mc_headtohead_v2/summary.csv"
out_dir <- if (length(args) >= 2) args[2] else "results/tables"
fig_dir <- "results/figures"
sup_dir <- out_dir
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(sup_dir, recursive = TRUE, showWarnings = FALSE)

d <- read.csv(in_csv, stringsAsFactors = FALSE)
message(sprintf("Loaded %d rows from %s", nrow(d), in_csv))

dgp_lab <- c(Beta25 = "Beta$(2,5)$", Gamma3 = "Gamma$(3)$",
             Exp1 = "Exponential", LogN = "Log-normal")
dgp_ord <- c("Beta25", "Gamma3", "Exp1", "LogN")

f2  <- function(x, k = 2) ifelse(is.finite(x), formatC(x, format = "f", digits = k), "---")
fpc <- function(x, k = 0) ifelse(is.finite(x),
                                 paste0(formatC(100 * x, format = "f", digits = k), "\\%"),
                                 "---")

g <- function(dgp, n, est, col) {
    v <- d[d$dgp_id == dgp & d$n == n & d$estimator == est, col]
    if (length(v) == 0) NA_real_ else as.numeric(v[1])
}

ns  <- sort(unique(d$n))
rows <- list()
for (dg in dgp_ord) for (nn in ns) {
    rows[[length(rows) + 1L]] <- data.frame(
        dgp_id = dg, dgp = dgp_lab[[dg]], n = nn,
        g2th  = g(dg, nn, "pmm_fp", "g2_theoretical"),
        g2r   = g(dg, nn, "pmm_fp", "g2_robust_coef2"),
        covo  = g(dg, nn, "ols_fp", "cov_coef2"),
        covp  = g(dg, nn, "pmm_fp", "cov_coef2"),
        predm = g(dg, nn, "mfp_fp", "pred_are_robust"),
        predp = g(dg, nn, "pmm_fp", "pred_are_robust"),
        stringsAsFactors = FALSE)
}
tab <- do.call(rbind, rows)
tab$red <- 1 - tab$g2r
write.csv(tab, file.path(sup_dir, "tab_headtohead.csv"), row.names = FALSE)

# ---------------------------------------------------------------------------
# Table 1: head-to-head efficiency
# ---------------------------------------------------------------------------
hdr <- c(
"\\begin{table}[t]",
"\\centering",
"\\caption{Efficiency of PMM-FP relative to OLS-FP on a matched fractional-polynomial model, over $M=1000$ replications. $\\hat g_2$ is the robust (IQR-based) ratio of slope-coefficient dispersion, $\\mathrm{Var}(\\hat\\beta_1^{\\mathrm{PMM}})/\\mathrm{Var}(\\hat\\beta_1^{\\mathrm{OLS}})$; smaller is better and the closed form predicts $g_2=1-\\gamma_3^2/(2+\\gamma_4)$. For the heaviest-tailed law (log-normal) the robust reduction exceeds the asymptotic $g_2$ because the OLS sampling distribution is itself heavy-tailed. Coverage is the 95\\% CI coverage of $\\beta_1$. The last two columns give the robust variance of the fitted response at the reference dose $x^\\ast=2$ relative to OLS-FP, for the standard \\texttt{mfp} fit (model selection) and for PMM-FP; values below~1 indicate lower prediction variance.}",
"\\label{tab:headtohead}",
"\\begin{tabular}{llrrrrrr}",
"\\toprule",
" & & \\multicolumn{3}{c}{slope $\\hat\\beta_1$ (PMM-FP vs OLS-FP)} & \\multicolumn{1}{c}{coverage} & \\multicolumn{2}{c}{pred.\\ eff.\\ at $x^\\ast$} \\\\",
"\\cmidrule(lr){3-5}\\cmidrule(lr){6-6}\\cmidrule(lr){7-8}",
"Error law & $n$ & $g_2$ (th.) & $\\hat g_2$ & reduction & OLS/PMM & \\texttt{mfp} & PMM-FP \\\\",
"\\midrule")
body <- character(0)
prev <- ""
for (i in seq_len(nrow(tab))) {
    r <- tab[i, ]
    lab <- if (r$dgp != prev) r$dgp else ""
    prev <- r$dgp
    body <- c(body, sprintf(
        "%s & %d & %s & %s & %s & %s/%s & %s & %s \\\\",
        lab, r$n, f2(r$g2th), f2(r$g2r), fpc(r$red),
        f2(r$covo), f2(r$covp), f2(r$predm), f2(r$predp)))
    if (r$n == max(ns) && i < nrow(tab)) body <- c(body, "\\addlinespace")
}
ftr <- c("\\bottomrule", "\\end{tabular}", "\\end{table}")
writeLines(c(hdr, body, ftr), file.path(out_dir, "tab_headtohead.tex"))
message("Wrote tab_headtohead.tex")

# ---------------------------------------------------------------------------
# Table 2: when-to-use guidance (data-anchored summaries)
# ---------------------------------------------------------------------------
# representative robust reductions at n=500 (stable regime)
red500 <- function(dg) {
    v <- 1 - g(dg, 500, "pmm_fp", "g2_robust_coef2"); if (!is.finite(v)) NA_real_ else v
}
wlines <- c(
"\\begin{table}[t]",
"\\centering",
"\\caption{When to use PMM-FP. The gain depends only on the residual shape (skewness $\\gamma_3$, kurtosis $\\gamma_4$); the mean structure is unchanged. PMM-FP reverts to OLS-FP under symmetry, so it is never harmful. Reductions are robust slope-variance reductions observed at $n=500$.}",
"\\label{tab:when-to-use}",
"\\begin{tabular}{lllc}",
"\\toprule",
"Residual shape & Example & Recommendation & Typ.\\ var.\\ reduction \\\\",
"\\midrule",
"Symmetric ($\\gamma_3\\approx0$) & Gaussian & Either; PMM-FP reverts to OLS-FP & $\\sim0\\%$ \\\\",
sprintf("Mild skew ($|\\gamma_3|\\lesssim1$) & Beta$(2,5)$ & PMM-FP: modest, safe gain & %s \\\\", fpc(red500("Beta25"))),
sprintf("Moderate skew & Gamma$(3)$ & PMM-FP recommended & %s \\\\", fpc(red500("Gamma3"))),
sprintf("Strong skew & Exponential & PMM-FP recommended & %s \\\\", fpc(red500("Exp1"))),
sprintf("Heavy tail & Log-normal & PMM-FP; report bootstrap SE & %s \\\\", fpc(red500("LogN"))),
"\\addlinespace",
"Negative-power FP term & --- & Use positive basis only (BD0 fails) & n/a \\\\",
"\\bottomrule",
"\\end{tabular}",
"\\end{table}")
writeLines(wlines, file.path(out_dir, "tab_when_to_use.tex"))
message("Wrote tab_when_to_use.tex")

# ---------------------------------------------------------------------------
# Figure: robust g2 vs n, per error law, with theoretical g2 reference
# ---------------------------------------------------------------------------
ok_fig <- requireNamespace("ggplot2", quietly = TRUE)
if (ok_fig) {
    library(ggplot2)
    pdat <- tab
    pdat$dgp <- factor(pdat$dgp_id, levels = dgp_ord,
                       labels = c("Beta(2,5)", "Gamma(3)", "Exponential", "Log-normal"))
    th <- aggregate(g2th ~ dgp, data = pdat, FUN = function(z) mean(z, na.rm = TRUE))
    p <- ggplot(pdat, aes(n, g2r, colour = dgp)) +
        annotate("rect", xmin = 60, xmax = 150, ymin = 0, ymax = 1.05,
                 alpha = 0.06, fill = "grey30") +
        geom_hline(data = th, aes(yintercept = g2th, colour = dgp),
                   linetype = "dashed", linewidth = 0.4, alpha = 0.8) +
        geom_line(linewidth = 0.7) + geom_point(size = 2) +
        scale_x_log10(breaks = ns) +
        coord_cartesian(ylim = c(0, 1.05)) +
        labs(x = "sample size n (log scale)",
             y = expression("robust " * hat(g)[2] * " = Var"[PMM] * " / Var"[OLS] * " (slope)"),
             colour = "error law",
             title = NULL) +
        theme_bw(base_size = 11) +
        theme(legend.position = "right",
              panel.grid.minor = element_blank())
    ggsave(file.path(fig_dir, "fig_efficiency_vs_n.pdf"), p,
           width = 6.2, height = 3.4)
    message("Wrote fig_efficiency_vs_n.pdf (dashed = theoretical g2; shaded = small-n caution)")
} else {
    message("ggplot2 unavailable — skipped figure")
}

message("build_headtohead.R done.")
