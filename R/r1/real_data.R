# =============================================================================
# R/r1/real_data.R — the four real data sets of revision R1 and small helpers
# shared by data_screen.R (rule B of PROTOCOL.md) and pilot_variance.R (rule B'
# of SPEC_variance_function.md). Sources and licences: data/r1/SOURCE.md.
# =============================================================================

#' The four real data sets.
#'
#' @return named list; each element has d (data frame), y (name of the outcome), bin
#'   and cont (names of the binary and of the continuous covariates).
load_sets <- function() {
  ab <- read.csv("data/r1/abalone/abalone.data", header = FALSE,
                 col.names = c("sex", "length", "diameter", "height", "whole", "shucked",
                               "viscera", "shell", "rings"))
  ab <- ab[ab$height > 0, ]
  ab$infant <- as.numeric(ab$sex == "I"); ab$male <- as.numeric(ab$sex == "M")
  pr <- read.table("data/r1/prostate/prostate.data", header = TRUE)
  pr$psa <- exp(pr$lpsa); pr$cavol <- exp(pr$lcavol); pr$weight <- exp(pr$lweight)
  e <- new.env(); utils::data("bodyfat", package = "mfp", envir = e)
  bo <- MASS::Boston; bo <- bo[bo$medv < 50, ]          # top-coded tracts excluded
  list(
    bodyfat  = list(d = e$bodyfat, y = "siri", bin = character(0),
                    cont = c("age", "weight", "height", "neck", "chest", "abdomen", "hip",
                             "thigh", "knee", "ankle", "biceps", "forearm", "wrist")),
    boston   = list(d = bo, y = "medv", bin = "chas",
                    cont = c("crim", "indus", "nox", "rm", "age", "dis", "tax", "ptratio",
                             "lstat")),
    abalone  = list(d = ab, y = "rings", bin = c("infant", "male"),
                    cont = c("length", "diameter", "height", "whole", "shucked", "viscera",
                             "shell")),
    prostate = list(d = pr, y = "psa", bin = "svi", cont = c("cavol", "weight", "age")))
}

#' Selected powers as text.
#'
#' @param p named list of powers.
#' @return character string.
show_powers <- function(p) {
  p <- p[vapply(p, length, 1L) > 0]
  if (!length(p)) return("(none)")
  paste(sprintf("%s(%s)", names(p), vapply(p, paste, "", collapse = ", ")), collapse = "; ")
}
#' Outcome on one of the three scales.
#'
#' @param y outcome.
#' @param scale "natural", "sqrt" or "log".
#' @return numeric vector.
transform_y <- function(y, scale) switch(scale, natural = y, sqrt = sqrt(y), log = log(y))
