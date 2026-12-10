#!/usr/bin/env Rscript
# =============================================================================
# R/r1/fig_diagnostics.R — Figure 1 of the revised manuscript: residual
# diagnostics for two analyses of the screening, one in which the test of
# constant variance rejects (Abalone, natural scale) and one in which it does
# not (body fat, natural scale).
#
# Left column:  normal Q-Q plot of the standardised residuals of the MFP model
#               fitted by least squares and by PMM2.
# Right column: absolute least-squares residual against the fitted mean, with
#               a lowess curve; a level curve means a constant spread.
#
# Output: paper/figs/fig_r1_diagnostics.pdf
# Usage (from the track root):  Rscript --vanilla R/r1/fig_diagnostics.R
# =============================================================================
suppressMessages(library(mfp))
source("R/r1/pmm2_core.R"); source("R/r1/mfp_pmm.R"); source("R/r1/real_data.R")
COL <- c(ls = "#1F6FEB", pmm = "#D9480F")      # checked for colour-vision deficiency
INK <- "#222222"; GRID <- "#DDDDDD"
sets <- load_sets()

#' One row of Figure 1: Q-Q plot and spread of the residuals.
#'
#' @param key name of an element of load_sets().
#' @param label title of the row.
#' @return nothing; draws two panels.
panel_row <- function(key, label) {
  s <- sets[[key]]; d <- s$d; d$resp <- d[[s$y]]
  vars <- c(s$cont, s$bin)
  ls <- mfp_ls(mfp_formula("resp", s$cont, s$bin), d, vars)
  rf <- mfp_refit(ls)
  e_ls <- as.numeric(resid(ls$fit)); e_pm <- as.numeric(d$resp - rf$fitted)
  z <- function(e) (e - mean(e)) / stats::sd(e)
  q <- stats::qnorm(stats::ppoints(length(e_ls)))
  lim <- range(c(z(e_ls), z(e_pm)))
  # Q-Q plot
  plot(q, sort(z(e_ls)), type = "n", xlab = "Normal quantile", ylab = "Standardised residual",
       ylim = lim, axes = FALSE, main = "")
  graphics::abline(0, 1, col = GRID, lwd = 1)
  graphics::points(q, sort(z(e_ls)), pch = 1, cex = 0.55, col = COL[["ls"]])
  graphics::points(q, sort(z(e_pm)), pch = 4, cex = 0.45, col = COL[["pmm"]])
  graphics::axis(1, col = GRID, col.axis = INK)
  graphics::axis(2, col = GRID, col.axis = INK, las = 1)
  graphics::mtext(label, side = 3, line = 0.6, adj = 0, font = 2, col = INK, cex = 0.85)
  graphics::legend("topleft", legend = c("Least squares", "PMM2"), pch = c(1, 4),
                   col = COL, bty = "n", text.col = INK, cex = 0.85)
  # spread against the fitted mean
  fit <- as.numeric(fitted(ls$fit))
  # fewer points, stronger ink: the same mark has to read at n = 252 and n = 4175
  plot(fit, abs(e_ls), pch = 16, cex = 0.35,
       col = grDevices::adjustcolor(COL[["ls"]], min(1, 0.25 + 150 / length(fit))),
       xlab = "Fitted mean (least squares)", ylab = "Absolute residual", axes = FALSE)
  lw <- stats::lowess(fit, abs(e_ls), f = 0.5)
  graphics::lines(lw, col = INK, lwd = 2)
  graphics::axis(1, col = GRID, col.axis = INK)
  graphics::axis(2, col = GRID, col.axis = INK, las = 1)
  graphics::mtext("Spread of the residuals", side = 3, line = 0.6, adj = 0, col = INK, cex = 0.85)
}

# the cairo device embeds the fonts in the file, which journals require; the plain
# device is the fallback where R was built without cairo
open_pdf <- if (capabilities("cairo")) grDevices::cairo_pdf else grDevices::pdf
open_pdf("paper/figs/fig_r1_diagnostics.pdf", width = 7, height = 6.2, pointsize = 10)
graphics::par(mfrow = c(2, 2), mar = c(4, 4.2, 2.2, 0.8), mgp = c(2.4, 0.7, 0), col.lab = INK)
panel_row("abalone", "Abalone, rings")
panel_row("bodyfat", "Body fat, percent")
invisible(grDevices::dev.off())
cat("written paper/figs/fig_r1_diagnostics.pdf\n")
