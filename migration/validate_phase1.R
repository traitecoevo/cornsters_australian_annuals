suppressPackageStartupMessages({library(targets); library(dplyr)})
# Phase 1 check: revision targets against the revision scripts' saved data (old private repo, outputs/revision/).
source("R/revision_data.R")
old <- readRDS("~/GitHub/australian_annuals/outputs/revision/revision_data.rds")
lh <- tar_read(rev_lh); grids <- tar_read(rev_grids)
cols <- c("species","lh_value","lh_class","lh_original","lh_main","lh_strict","growth_form","lh_obligate","lh_herbaceous")
a <- arrange(lh[, cols], species); b <- arrange(as_tibble(old$lh)[, cols], species)
cat("lh rows new/old:", nrow(a), nrow(b), " identical:", isTRUE(all.equal(as.data.frame(a), as.data.frame(b), check.attributes = FALSE)), "\n")
if (nrow(a) == nrow(b)) for (cc in cols) { d <- sum(a[[cc]] != b[[cc]] | xor(is.na(a[[cc]]), is.na(b[[cc]])), na.rm = TRUE); if (d) cat("  differs:", cc, d, "\n") }
cmp <- function(x, y) { x <- arrange(as.data.frame(x), cell, establishment_means); y <- arrange(as.data.frame(y), cell, establishment_means)
  y <- y[, names(x)]; isTRUE(all.equal(x, y, check.attributes = FALSE, tolerance = 1e-10)) }
for (nm in names(old$grids)) {
  n <- grids[[nm]]; o <- old$grids[[nm]]
  dm <- table(rev_model_frame(n)$establishment_means); do <- table(rev_model_frame(o)$establishment_means)
  cat(sprintf("%-19s rows %d/%d identical=%s  model cells native %d/%d introduced %d/%d\n", nm, nrow(n), nrow(o), cmp(n, o),
              dm["native"], do["native"], dm["introduced"], do["introduced"]))
}
cat("climate land identical:", isTRUE(all.equal(as.data.frame(arrange(tar_read(rev_grid_climate_land), cell)), as.data.frame(arrange(old$grid_climate, cell)), check.attributes = FALSE)), "\n")
cat("climate centroid identical:", isTRUE(all.equal(as.data.frame(arrange(tar_read(rev_grid_climate_centroid), cell)), as.data.frame(arrange(old$grid_climate_centroid, cell)), check.attributes = FALSE)), "\n")

# The grids differ only through 35 of 16.3 M records (4 species: Eucosia umbrosa, Lachenalia flava, Polypogon maritimus,
# Symphyotrichum novi-belgii): this repo's individuals_filtered was built after commit b3e1b28 (every APCalign call
# honours the pinned APC release), the revision scripts' copy before it. Size of the difference in the main model frame:
mf_n <- rev_model_frame(grids$main); mf_o <- rev_model_frame(old$grids$main)
d <- inner_join(mf_n, mf_o, by = c("cell", "establishment_means"), suffix = c("", "_old"))
cat("main model frame: cells", nrow(mf_n), "/", nrow(mf_o), "; cells with any richness change:",
    sum(d$n_annual != d$n_annual_old | d$n_perennial != d$n_perennial_old),
    "; max |change| in n_annual", max(abs(d$n_annual - d$n_annual_old)), ", n_perennial", max(abs(d$n_perennial - d$n_perennial_old)), "\n")
