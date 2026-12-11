#!/usr/bin/env Rscript
# =============================================================================
# R/r1/export_tables.R - the tables and the figure under their numbers in the
# paper, for comparison with the printed article.
#
# Reads the LaTeX tables written by R/r1/make_paper_tables.R, so every cell has
# the digits that are printed, and writes them as CSV files with the rows and
# the columns of the paper. Grouped column heads are joined to the column name
# ("Power: MFP"). Figure 1 is copied.
#
# Output: results/r1/tables/Table_1.csv ... Table_5.csv,
#         results/r1/tables/Table_S1.csv ... Table_S5.csv,
#         results/r1/figures/Figure_1.pdf
# Usage (from the top directory):  Rscript --vanilla R/r1/export_tables.R
# =============================================================================
TABLE_FILES <- c(
  Table_1  = "tab_r1_a1.tex",         # Study 1, n = 100 and 1000
  Table_2  = "tab_r1_a5.tex",         # Study 2, Gamma(3) errors
  Table_3  = "tab_r1_a3.tex",         # Study 3, selected settings
  Table_4  = "tab_r1_a4.tex",         # Study 4
  Table_5  = "tab_r1_screen.tex",     # real data: the three screenings
  Table_S1 = "stab_r1_a1.tex",        # Study 1, all sample sizes
  Table_S2 = "stab_r1_a5.tex",        # Study 2, both error laws
  Table_S3 = "stab_r1_a3.tex",        # Study 3, all settings
  Table_S4 = "stab_r1_a3_proc.tex",   # Study 3, course of PMM-MFP
  Table_S5 = "stab_r1_a3_f1.tex"      # Study 3, F1 and exact recovery
)

#' Plain text of a LaTeX table cell.
#'
#' @param x character vector of cells.
#' @return the cells without mathematics markup; 2\times10^{-7} becomes 2e-7.
plain_cell <- function(x) {
  x <- gsub("\\\\times10\\^\\{(-?[0-9]+)\\}", "e\\1", x)
  x <- gsub("\\\\mathrm\\{([^}]*)\\}", "\\1", x)
  x <- gsub("\\^\\{\\\\dagger\\}", " (first version)", x)
  x <- gsub("\\^\\{a\\}", " (scaled deviance)", x)
  x <- gsub("\\^\\{b\\}", " (dispersion 1)", x)
  x <- gsub("\\\\hat *", "estimated ", x)
  x <- gsub("\\\\lambda", "lambda", x)
  x <- gsub("\\\\max", "max", x)
  x <- gsub("\\\\%", "%", x)
  trimws(gsub("[${}]", "", x))
}

#' Cells of one LaTeX table row.
#'
#' @param line a row ending in a double backslash.
#' @return character vector, one element per cell.
split_row <- function(line) {
  line <- sub(" *\\\\\\\\ *$", "", line)
  trimws(strsplit(paste0(line, " "), "&", fixed = TRUE)[[1]])
}

#' Group head of every column, from a row of \multicolumn cells.
#'
#' @param line LaTeX row with the group heads.
#' @return character vector, one element per column, "" where there is no group.
group_heads <- function(line) {
  cells <- split_row(line)
  pattern <- "^\\\\multicolumn\\{([0-9]+)\\}\\{c\\}\\{(.*)\\}$"
  grouped <- grepl(pattern, cells)
  width <- ifelse(grouped, suppressWarnings(as.integer(sub(pattern, "\\1", cells))), 1L)
  rep(ifelse(grouped, plain_cell(sub(pattern, "\\2", cells)), ""), width)
}

#' Read a generated LaTeX table.
#'
#' @param file path of the .tex file.
#' @return data frame of character columns, as printed.
read_tex_table <- function(file) {
  lines <- readLines(file)
  top <- grep("^\\\\toprule", lines)
  mid <- grep("^\\\\midrule", lines)
  bottom <- grep("^\\\\bottomrule", lines)
  head_lines <- grep("^\\\\cmidrule", lines[(top + 1):(mid - 1)], value = TRUE, invert = TRUE)
  columns <- plain_cell(split_row(head_lines[length(head_lines)]))
  if (length(head_lines) == 2L) {
    group <- group_heads(head_lines[1])
    stopifnot(length(group) == length(columns))
    columns <- ifelse(nzchar(group), paste0(group, ": ", columns), columns)
  }
  cells <- lapply(lines[(mid + 1):(bottom - 1)], function(l) plain_cell(split_row(l)))
  stopifnot(all(lengths(cells) == length(columns)), !anyDuplicated(columns))
  out <- as.data.frame(do.call(rbind, cells), stringsAsFactors = FALSE)
  names(out) <- columns
  out
}

table_dir <- file.path("results", "r1", "tables")
figure_dir <- file.path("results", "r1", "figures")
dir.create(table_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)
for (name in names(TABLE_FILES)) {
  tab <- read_tex_table(file.path("paper", "biomj", TABLE_FILES[[name]]))
  utils::write.csv(tab, file.path(table_dir, paste0(name, ".csv")), row.names = FALSE)
  cat(sprintf("%s.csv: %d rows, %d columns\n", name, nrow(tab), ncol(tab)))
}
stopifnot(file.copy(file.path("paper", "figs", "fig_r1_diagnostics.pdf"),
                    file.path(figure_dir, "Figure_1.pdf"), overwrite = TRUE))
