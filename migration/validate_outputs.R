# Compares every CSV in outputs/revision/ (this pipeline) with the file of the same name written by the revision
# scripts (australian_annuals_old_private, outputs/revision/). Per file: shape, text columns, and the largest relative
# difference in any numeric column. Run from the repo root: Rscript migration/validate_outputs.R
suppressPackageStartupMessages({library(dplyr); library(readr)})
old_dir <- path.expand("~/GitHub/australian_annuals/outputs/revision"); new_dir <- "outputs/revision"
files <- sort(list.files(new_dir, pattern = "\\.csv$", recursive = TRUE))
res <- purrr::map_dfr(files, function(f) {
  of <- file.path(old_dir, f)
  if (!file.exists(of)) return(tibble(file = f, status = "no revision-script copy"))
  o <- read_csv(of, show_col_types = FALSE, guess_max = 1e5); n <- read_csv(file.path(new_dir, f), show_col_types = FALSE, guess_max = 1e5)
  if (!identical(names(o), names(n))) return(tibble(file = f, status = "columns differ"))
  if (nrow(o) != nrow(n)) return(tibble(file = f, status = sprintf("rows %d (revision %d)", nrow(n), nrow(o))))
  num <- names(o)[vapply(o, is.numeric, TRUE) & vapply(n, is.numeric, TRUE)]
  chr <- setdiff(names(o), num)
  bad_chr <- chr[!vapply(chr, function(cc) identical(as.character(o[[cc]]), as.character(n[[cc]])), TRUE)]
  r <- vapply(num, function(cc) suppressWarnings(max(abs(n[[cc]] - o[[cc]]) / pmax(abs(o[[cc]]), 1e-12), na.rm = TRUE)), 0)
  r[!is.finite(r)] <- 0
  tibble(file = f, status = if (length(bad_chr)) paste("text differs:", paste(bad_chr, collapse = ", ")) else "ok",
         max_rel_diff = if (length(r)) max(r) else 0, worst_col = if (length(r)) names(r)[which.max(r)] else NA_character_)
})
options(width = 200); print(as.data.frame(res), right = FALSE)
