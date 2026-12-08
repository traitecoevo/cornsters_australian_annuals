# Phase 2 check: every CSV the revision's 02_models.R wrote, against this pipeline's copy (outputs/revision/).
# Reports the largest absolute and relative difference per numeric column.
suppressPackageStartupMessages({library(dplyr); library(readr)})
old_dir <- "~/GitHub/australian_annuals/outputs/revision"; new_dir <- "outputs/revision"
files <- c(paste0("coefficients_", c("main", "strict_facultative_as_perennial", "submitted_coding", "excl_domestic_naturalised",
                                     "obligate_facultative_omitted", "herbaceous_only"), ".csv"),
           paste0("fit_r2_rse_", c("main", "strict_facultative_as_perennial", "submitted_coding", "excl_domestic_naturalised",
                                   "obligate_facultative_omitted", "herbaceous_only"), ".csv"),
           "sensitivity_domestic_invaders_coefficients.csv", "sensitivity_domestic_invaders_fit.csv",
           "sensitivity_life_history_coefficients.csv", "sensitivity_life_history_fit.csv",
           "slopes_by_group_main.csv", "overdispersion_fraction_model.csv", "morans_I_residuals.csv",
           "spatial_sensitivity_coefficients.csv")
for (f in files) {
  o <- read_csv(file.path(old_dir, f), show_col_types = FALSE); n <- read_csv(file.path(new_dir, f), show_col_types = FALSE)
  if (!identical(dim(o), dim(n)) || !identical(names(o), names(n))) { cat(sprintf("%-50s SHAPE DIFFERS %s vs %s\n", f, paste(dim(n), collapse = "x"), paste(dim(o), collapse = "x"))); next }
  chr <- names(o)[!sapply(o, is.numeric)]
  bad_chr <- chr[!vapply(chr, function(cc) identical(o[[cc]], n[[cc]]), logical(1))]
  num <- names(o)[sapply(o, is.numeric)]
  d <- vapply(num, function(cc) max(abs(n[[cc]] - o[[cc]]), na.rm = TRUE), 0)
  r <- vapply(num, function(cc) max(abs(n[[cc]] - o[[cc]]) / pmax(abs(o[[cc]]), 1e-12), na.rm = TRUE), 0)
  w <- which.max(r)
  cat(sprintf("%-50s max rel diff %.2g (%s)%s\n", f, max(r), names(r)[w], if (length(bad_chr)) paste(" text differs:", paste(bad_chr, collapse = ",")) else ""))
}
