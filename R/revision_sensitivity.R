# Revision (Ecology Letters resubmission, Dec 2026): robustness checks (Appendix S2).
# Ported from the revision scripts (australian_annuals_old_private, revision/04, 09, 10, 11, 13 (b), 14 and 28).
# Each function returns tables (and fits where a figure needs them); the targets write the files.

# ---------------------------------------------------------------------------
# Record cut-offs (step 13 b; Figs S14-S16, Tables S15-S17)
# ---------------------------------------------------------------------------
rev_cutoff_sensitivity <- function(grid, cutoffs = c(100, 250, 500, 1000)) {
  purrr::map_dfr(cutoffs, function(k) {
    d <- rev_model_frame(grid, cutoff = k); f <- rev_fit(d)
    dplyr::bind_rows(rev_group_slopes(f) |> dplyr::mutate(kind = "slope"),
                     rev_fit_table(d, list(three = rev_vars)) |>
                       dplyr::transmute(response, slope = group, estimate = r2, std.error = rse, kind = "fit", n)) |>
      dplyr::mutate(cutoff = k, n_cells_native = sum(d$establishment_means == "native"),
                    n_cells_introduced = sum(d$establishment_means == "introduced"))
  })
}

# ---------------------------------------------------------------------------
# Climate over land (step 9; Table S22). Main analysis: land-mean climate, cells >= 50% land. Compared with the
# submitted method (centroid climate) and intermediate versions.
# ---------------------------------------------------------------------------
rev_land_climate_sensitivity <- function(individuals_status, grid_main, grid_centroid, land_any) {
  grid_land_all <- make_rev_grid(individuals_status, "lh_main", "em_state", land_any)
  dm_main <- rev_model_frame(grid_main)
  dm_c <- rev_model_frame(grid_centroid)
  dm_l_all <- rev_model_frame(grid_land_all)
  lf <- dplyr::select(land_any, cell, land_frac)
  dm_c50 <- dm_c |> dplyr::left_join(lf, by = "cell") |> dplyr::filter(land_frac >= 0.5)
  dm_l_same <- dplyr::semi_join(dm_l_all, dm_c, by = c("cell", "establishment_means"))

  cmpclim <- dplyr::inner_join(dplyr::distinct(dm_c, cell, c12 = bio12, c15 = bio15, c8 = bio8),
                               dplyr::distinct(land_any, cell, l12 = bio12, l15 = bio15, l8 = bio8), by = "cell")
  clim_agree <- purrr::map_dfr(c("12", "15", "8"), function(b) {
    x <- cmpclim[[paste0("c", b)]]; y <- cmpclim[[paste0("l", b)]]
    if (b == "12") { x <- log10(x + 1); y <- log10(y + 1) }
    f <- stats::lm(y ~ x)
    tibble::tibble(variable = c(`12` = "log10 bio12", `15` = "bio15", `8` = "bio8")[[b]], n_cells = length(x),
                   r2 = summary(f)$r.squared, rse = stats::sigma(f), mean_abs_diff = mean(abs(y - x)), max_abs_diff = max(abs(y - x)))
  })

  sets <- list(`land-mean climate, cells >= 50% land (main)` = dm_main, `centroid climate (submitted method)` = dm_c,
               `land-mean climate, same cells as submitted` = dm_l_same, `centroid climate, cells >= 50% land` = dm_c50,
               `land-mean climate, all cells with any land` = dm_l_all)
  res <- purrr::imap(sets, function(dm, nm) {
    fits <- rev_fit(dm)
    list(slopes = rev_group_slopes(fits) |>
           dplyr::mutate(version = nm, n_cells_native = sum(dm$establishment_means == "native"),
                         n_cells_introduced = sum(dm$establishment_means == "introduced"), .before = 1),
         fit = rev_fit_table(dm, list(three = rev_vars)) |> dplyr::mutate(version = nm, .before = 1))
  })
  list(land_fraction = dplyr::select(land_any, cell, x, y, land_frac, bio12, bio15, bio8),
       climate_agreement = clim_agree,
       slopes = purrr::map_dfr(res, "slopes"), fit = purrr::map_dfr(res, "fit"),
       dm_land_all = dm_l_all)
}

# ---------------------------------------------------------------------------
# Rarefaction (step 14; Fig. S17, Tables S18-S19): pooled records per cell, 20 permutations, power law, richness
# at 500 records (fit_accumulation() of the main pipeline); models refitted on the main analysis's cells.
# ---------------------------------------------------------------------------
rev_rarefaction_records <- function(individuals_status, grid_main) {
  individuals_status |>
    dplyr::semi_join(dplyr::distinct(grid_main, cell), by = "cell") |>
    dplyr::transmute(cell, species, establishment_means = em_state, life_history = lh_main) |>
    dplyr::filter(establishment_means %in% c("native", "introduced"))
}

rev_rarefied_frame <- function(accumulation, grid_main) {
  rar <- accumulation |>
    dplyr::filter(n_records >= 500) |>
    dplyr::transmute(cell, native.n_annual = S_native_annual_500, native.n_perennial = S_native_perennial_500,
                     introduced.n_annual = S_introduced_annual_500, introduced.n_perennial = S_introduced_perennial_500) |>
    tidyr::pivot_longer(-cell, names_to = c("establishment_means", ".value"), names_sep = "\\.")
  g_rar <- grid_main |>
    dplyr::select(-n_annual, -n_perennial, -n_species_total, -frac_annuals) |>
    dplyr::inner_join(rar, by = c("cell", "establishment_means"))
  dm_raw <- rev_model_frame(grid_main)
  # rarefied values are continuous: keep the raw-data cell set; the fraction model uses rounded counts
  g_rar |>
    dplyr::semi_join(dm_raw, by = c("cell", "establishment_means")) |>
    dplyr::filter(n_annual > 0, n_perennial > 0) |>
    dplyr::mutate(n_annual = round(n_annual), n_perennial = round(n_perennial), n_species_total = n_annual + n_perennial,
                  frac_annuals = n_annual / n_species_total) |>
    dplyr::filter(n_annual > 0, n_perennial > 0)
}

rev_rarefaction <- function(dm_rar, set_main) {
  f_rar <- rev_fit(dm_rar)
  list(slopes = dplyr::bind_rows(rev_group_slopes(set_main$fits) |> dplyr::mutate(data = "raw"),
                                 rev_group_slopes(f_rar) |> dplyr::mutate(data = "rarefied")),
       coefs = rev_coef_table(f_rar, dm_rar),
       fit = rev_fit_table(dm_rar, list(three = rev_vars)))
}

# ---------------------------------------------------------------------------
# Within families (step 10; Figs S19-S22, Tables S23-S25). Richness counts only the family's species; cells are
# selected on the cell's total effort (>= 500 records) plus >= 2 annual and >= 2 perennial species of the family.
# Brassicaceae and Rosaceae: too few species (counted only).
# ---------------------------------------------------------------------------
rev_families_list <- c("Asteraceae", "Fabaceae", "Poaceae")

rev_add_family <- function(individuals_status, version = apc_version) {
  gen_fam <- apc_resources(version)$APC |>
    dplyr::filter(taxonomic_status == "accepted", !is.na(family)) |>
    dplyr::transmute(genus = stringr::word(canonical_name, 1), family) |>
    dplyr::distinct(genus, .keep_all = TRUE)
  individuals_status |>
    dplyr::mutate(genus = stringr::word(species, 1)) |>
    dplyr::left_join(gen_fam, by = "genus")
}

rev_family_species_counts <- function(ind_fam, grid_main, families = c(rev_families_list, "Brassicaceae", "Rosaceae")) {
  main_cells <- dplyr::distinct(rev_model_frame(grid_main), cell)
  ind_fam |>
    dplyr::filter(family %in% families, !is.na(lh_main), em_state %in% c("native", "introduced")) |>
    dplyr::semi_join(main_cells, by = "cell") |>
    dplyr::distinct(family, em_state, lh_main, species) |>
    dplyr::count(family, establishment_means = em_state, lh_main) |>
    tidyr::pivot_wider(names_from = lh_main, values_from = n, values_fill = 0)
}

rev_family_model <- function(ind_fam, fm, grid_main, grid_climate) {
  effort <- dplyr::distinct(grid_main, cell, n_obs_cell_all = n_obs_per_cell)
  g <- make_rev_grid(dplyr::filter(ind_fam, family == fm), "lh_main", "em_state", grid_climate) |>
    dplyr::select(-n_obs_per_cell) |>
    dplyr::left_join(effort, by = "cell") |>
    dplyr::rename(n_obs_per_cell = n_obs_cell_all)
  dm <- rev_model_frame(g)
  stopifnot(all(table(factor(dm$establishment_means, c("native", "introduced"))) >= 30))
  fits <- rev_fit(dm)
  list(family = fm, dm = dm,
       slopes = rev_group_slopes(fits) |>
         dplyr::mutate(family = fm, n_cells_native = sum(dm$establishment_means == "native"),
                       n_cells_introduced = sum(dm$establishment_means == "introduced"), .before = 1),
       fit = rev_fit_table(dm, list(three = rev_vars)) |> dplyr::mutate(family = fm, .before = 1))
}

rev_family_partial_plot <- function(fam) {
  rev_partial_plot(rev_partial_data(fam$dm)) +
    patchwork::plot_annotation(title = fam$family,
                               theme = ggplot2::theme(plot.title = ggplot2::element_text(face = "bold.italic", size = 13)))
}

rev_families_slopes <- function(fams, slopes_main, grid_main) {
  dm <- rev_model_frame(grid_main)
  all_sl <- slopes_main |>
    dplyr::transmute(family = "All species", n_cells_native = sum(dm$establishment_means == "native"),
                     n_cells_introduced = sum(dm$establishment_means == "introduced"),
                     response, term, slope, estimate, std.error)
  dplyr::bind_rows(all_sl, purrr::map_dfr(fams, "slopes")) |>
    dplyr::mutate(z = estimate / std.error, p = 2 * stats::pnorm(-abs(z)))
}

# Forest plot: native and introduced slopes (95% CI) per family and for all species (Fig. S19)
rev_families_plot <- function(slopes, families = rev_families_list) {
  lab_term <- c(`log10(bio12 + 1)` = "log10 MAP", bio15 = "Precipitation seasonality", bio8 = "Mean temp. wettest quarter")
  lab_resp <- c(frac = "Fraction annual (logit)", n_annual = "Annual richness (log10)", n_perennial = "Perennial richness (log10)")
  fp <- slopes |>
    dplyr::filter(slope != "native minus introduced") |>
    dplyr::mutate(family = factor(family, rev(c("All species", families))), term = factor(lab_term[term], lab_term),
                  response = factor(lab_resp[response], lab_resp))
  ggplot2::ggplot(fp, ggplot2::aes(estimate, family, colour = slope)) +
    ggplot2::geom_vline(xintercept = 0, colour = "grey60", linetype = 2) +
    ggplot2::geom_pointrange(ggplot2::aes(xmin = estimate - 1.96 * std.error, xmax = estimate + 1.96 * std.error),
                             position = ggplot2::position_dodge(width = 0.5), size = 0.25) +
    ggplot2::scale_colour_manual(values = em_cols, name = NULL) +
    ggplot2::facet_grid(response ~ term, scales = "free_x") +
    ggplot2::labs(x = "Slope (95% CI)", y = NULL) + ggplot2::theme_bw(10) +
    ggplot2::theme(legend.position = "bottom", strip.background = ggplot2::element_rect(fill = "grey95"),
                   axis.text.y = ggplot2::element_text(face = "italic"))
}

# ---------------------------------------------------------------------------
# Spatial autocorrelation (step 11; Fig. S18, Table S21): every main model refitted with an exponential spatial
# covariance (glmmTMB exp(); one field per flora, shared covariance parameters; positions in 100-km units).
# ---------------------------------------------------------------------------
rev_spatial_frame <- function(dm) {
  dm |>
    dplyr::mutate(xk = x * 111.32 * cos(25 * pi / 180), yk = y * 110.57,      # km, equal-distance at ~25 deg S
                  lmap = log10(bio12 + 1), em = factor(establishment_means, c("introduced", "native")),
                  pos = glmmTMB::numFactor(round(xk / 100, 4), round(yk / 100, 4)), grp = em)
}

rev_spatial_specs <- function() list(
  n_annual = list(lhs = "log10(n_annual)", fam = stats::gaussian()),
  n_perennial = list(lhs = "log10(n_perennial)", fam = stats::gaussian()),
  frac = list(lhs = "cbind(n_annual, n_perennial)", fam = glmmTMB::betabinomial())
)

# One response: fits without and with the spatial term.
rev_spatial_fit <- function(dm, response) {
  s <- rev_spatial_specs()[[response]]
  rhs <- "(lmap + bio15 + bio8) * em"
  f_sp <- stats::as.formula(paste(s$lhs, "~", rhs, "+ exp(pos + 0 | grp)"))
  f0 <- glmmTMB::glmmTMB(stats::as.formula(paste(s$lhs, "~", rhs)), data = dm, family = s$fam)
  # an optimiser error (e.g. NA/NaN gradient) is treated like a non-converged fit: retry, then fall back
  f1 <- tryCatch(glmmTMB::glmmTMB(f_sp, data = dm, family = s$fam), error = function(e) NULL)
  if (is.null(f1) || !isTRUE(f1$sdr$pdHess)) {   # retry from the non-spatial estimates, start range ~300 km (3 units)
    nth <- if (is.null(f1)) 2 else length(f1$fit$par[names(f1$fit$par) == "theta"])
    st <- list(beta = unname(glmmTMB::fixef(f0)$cond), theta = c(log(0.4), rep(log(3), nth - 1)))
    f1 <- tryCatch(glmmTMB::glmmTMB(f_sp, data = dm, family = s$fam, start = st,
                                    control = glmmTMB::glmmTMBControl(optimizer = stats::optim, optArgs = list(method = "BFGS"))),
                   error = function(e) f1)
  }
  if ((is.null(f1) || !isTRUE(f1$sdr$pdHess)) && response == "frac") {   # fall back: binomial + spatial field
    message("frac: beta-binomial spatial fit not identifiable; using binomial + spatial field")
    f1 <- glmmTMB::glmmTMB(f_sp, data = dm, family = stats::binomial())
  }
  list(nonspatial = f0, spatial = f1)
}

rev_spatial_slopes <- function(fits) {
  purrr::imap_dfr(fits, function(f, r) purrr::imap_dfr(f, function(fit, m) {
    b <- glmmTMB::fixef(fit)$cond; V <- stats::vcov(fit)$cond
    purrr::map_dfr(c("lmap", "bio15", "bio8"), function(t) {
      ti <- paste0(t, ":emnative")
      tibble::tibble(response = r, model = m, term = t, slope = c("introduced", "native", "native minus introduced"),
                     estimate = c(b[t], b[t] + b[ti], b[ti]),
                     std.error = sqrt(c(V[t, t], V[t, t] + V[ti, ti] + 2 * V[t, ti], V[ti, ti])))
    })
  })) |> dplyr::mutate(z = estimate / std.error, p = 2 * stats::pnorm(-abs(z)))
}

rev_spatial_aic <- function(fits) {
  purrr::imap_dfr(fits, function(f, r) {
    th <- f$spatial$fit$par[names(f$spatial$fit$par) == "theta"]
    tibble::tibble(response = r, AIC_nonspatial = stats::AIC(f$nonspatial), AIC_spatial = stats::AIC(f$spatial),
                   range_km = 100 * exp(th[length(th)]),   # last theta = log(range), 100-km units
                   sd_spatial = exp(th[1]),
                   converged = isTRUE(f$spatial$fit$convergence == 0), pdHess = isTRUE(f$spatial$sdr$pdHess))
  })
}

# Correlograms of residuals: Moran's I in 100 km distance classes, per group
rev_moran_classes <- function(res, xy, breaks = seq(0, 2000, 100)) {
  d <- as.matrix(stats::dist(xy)); z <- (res - mean(res)) / stats::sd(res); n <- length(z)
  purrr::map_dfr(seq_len(length(breaks) - 1), function(k) {
    w <- (d > breaks[k] & d <= breaks[k + 1]) * 1; diag(w) <- 0; S0 <- sum(w)
    tibble::tibble(dist_km = (breaks[k] + breaks[k + 1]) / 2,
                   I = if (S0 > 0) (n / S0) * sum(w * outer(z, z)) / sum(z^2) else NA_real_, n_pairs = S0 / 2)
  })
}

rev_spatial_correlograms <- function(fits, dm) {
  purrr::imap_dfr(fits, function(f, r) purrr::imap_dfr(f, function(fit, m) {
    res <- stats::residuals(fit, type = "pearson")
    purrr::map_dfr(c("native", "introduced"), function(g) {
      i <- which(dm$establishment_means == g)
      rev_moran_classes(res[i], cbind(dm$xk[i], dm$yk[i])) |> dplyr::mutate(response = r, model = m, group = g)
    })
  }))
}

rev_correlogram_plot <- function(cg) {
  lab_resp <- c(frac = "Fraction annual", n_annual = "Annual richness", n_perennial = "Perennial richness")
  ggplot2::ggplot(cg |> dplyr::mutate(response = factor(lab_resp[response], lab_resp),
                                      model = factor(model, c("nonspatial", "spatial"),
                                                     c("without spatial term", "with exponential spatial term"))),
                  ggplot2::aes(dist_km, I, colour = group, linetype = model)) +
    ggplot2::geom_hline(yintercept = 0, colour = "grey60") + ggplot2::geom_line(linewidth = 0.6) + ggplot2::geom_point(size = 0.8) +
    ggplot2::scale_colour_manual(values = em_cols, name = NULL) + ggplot2::scale_linetype_manual(values = c(1, 2), name = NULL) +
    ggplot2::facet_wrap(~ response, nrow = 1) + ggplot2::labs(x = "Distance between grid cells (km)", y = "Moran's I of residuals") +
    ggplot2::theme_bw(10) + ggplot2::theme(legend.position = "bottom", strip.background = ggplot2::element_rect(fill = "grey95"))
}

# Table S20, last column (step 28): Moran's I with smooth climate terms, on the same basis as the first column
# (k = 8 nearest neighbours on cell centres in degrees; Gaussian log10 richness; binomial fraction, Pearson residuals).
rev_spatial_smooth_check <- function(dm, morans_main) {
  dm <- dplyr::mutate(dm, lmap = log10(bio12 + 1))
  mor <- function(res, d) {
    nb <- spdep::knn2nb(spdep::knearneigh(cbind(d$x, d$y), k = 8))
    mt <- spdep::moran.test(res, spdep::nb2listw(nb, style = "W")); c(I = unname(mt$estimate[1]), p = mt$p.value)
  }
  specs <- list(n_annual = list(lhs = "log10(n_annual)", fam = stats::gaussian()),
                n_perennial = list(lhs = "log10(n_perennial)", fam = stats::gaussian()),
                frac = list(lhs = "cbind(n_annual, n_perennial)", fam = stats::binomial()))
  res <- purrr::map_dfr(c("native", "introduced"), function(g) {
    d <- dplyr::filter(dm, establishment_means == g)
    purrr::imap_dfr(specs, function(s, r) {
      f_lin <- mgcv::gam(stats::as.formula(paste(s$lhs, "~ lmap + bio15 + bio8")), data = d, family = s$fam)
      f_smo <- mgcv::gam(stats::as.formula(paste(s$lhs, "~ s(lmap) + s(bio15) + s(bio8)")), data = d, family = s$fam)
      m0 <- mor(stats::residuals(f_lin, type = "pearson"), d); m1 <- mor(stats::residuals(f_smo, type = "pearson"), d)
      tibble::tibble(response = r, group = g, n_cells = nrow(d), I_linear = m0[["I"]], I_smooth = m1[["I"]], p_smooth = m1[["p"]],
                     edf_smooth = sum(f_smo$edf) - 1)
    })
  })
  res <- dplyr::left_join(res, dplyr::select(morans_main, response, group, I_main = morans_I), by = c("response", "group"))
  stopifnot(all(abs(res$I_linear - res$I_main) < 0.005))   # linear fits reproduce the first column
  res
}

# ---------------------------------------------------------------------------
# The 19 WorldClim variables (step 4; Table S8): correlation with the three predictors across the native model
# cells, Australian vs global spread, and the R2 / RSE gain when each is added to the three-predictor model.
# ---------------------------------------------------------------------------
wc_names <- c(bio1 = "Annual mean temperature", bio2 = "Mean diurnal range", bio3 = "Isothermality",
  bio4 = "Temperature seasonality", bio5 = "Max temp of warmest month", bio6 = "Min temp of coldest month",
  bio7 = "Temperature annual range", bio8 = "Mean temp of wettest quarter", bio9 = "Mean temp of driest quarter",
  bio10 = "Mean temp of warmest quarter", bio11 = "Mean temp of coldest quarter", bio12 = "Annual precipitation",
  bio13 = "Precip of wettest month", bio14 = "Precip of driest month", bio15 = "Precipitation seasonality",
  bio16 = "Precip of wettest quarter", bio17 = "Precip of driest quarter", bio18 = "Precip of warmest quarter",
  bio19 = "Precip of coldest quarter")
wc_precip_amount <- paste0("bio", c(12:14, 16:19))

rev_worldclim_table <- function(dm, worldclim_tifs_all) {
  tx <- function(v, x) if (v %in% wc_precip_amount) log10(x + 1) else x
  cells <- dplyr::filter(dm, establishment_means == "native")
  base_X <- cells |> dplyr::transmute(lmap = log10(bio12 + 1), bio15, bio8)
  coll <- purrr::map_dfr(names(wc_names), function(v) {
    y <- tx(v, cells[[v]]); r <- stats::cor(y, base_X)
    tibble::tibble(var = v, r_logMAP = r[1], r_bio15 = r[2], r_bio8 = r[3],
                   r2_from_3 = if (v %in% rev_vars) 1 else summary(stats::lm(y ~ ., data = base_X))$r.squared)
  })

  # correlated groups: varimax-rotated PCA (3 components) of the 19 variables across the same cells
  Xall <- sapply(names(wc_names), function(v) tx(v, cells[[v]]))
  pca <- stats::prcomp(Xall, scale. = TRUE)
  vm <- stats::varimax(pca$rotation[, 1:3] %*% diag(pca$sdev[1:3]))
  ld <- unclass(vm$loadings); colnames(ld) <- paste0("RC", 1:3)
  axes <- tibble::tibble(var = rownames(ld), RC1 = ld[, 1], RC2 = ld[, 2], RC3 = ld[, 3],
                         axis = apply(abs(ld), 1, which.max), loading = ld[cbind(seq_len(nrow(ld)), axis)])
  axis_share <- colSums(ld^2) / ncol(Xall)
  axes <- dplyr::bind_rows(axes, tibble::tibble(var = "variance_share", RC1 = axis_share[1], RC2 = axis_share[2], RC3 = axis_share[3])) |>
    dplyr::mutate(dplyr::across(where(is.double), ~ round(.x, 3)))

  # spread: % of the global 5th-95th percentile range within the Australian 5th-95th percentile range (0.75 deg,
  # Antarctica dropped); precipitation amounts on log10(x + 1), as in the models and Fig. S2
  coverage <- function(a, g, log) {
    if (log) { a <- log10(a + 1); g <- log10(g + 1) }
    qa <- stats::quantile(a, c(0.05, 0.95)); qg <- stats::quantile(g, c(0.05, 0.95))
    100 * max(0, min(qa[2], qg[2]) - max(qa[1], qg[1])) / (qg[2] - qg[1])
  }
  glob <- purrr::map_dfr(names(wc_names), function(v) {
    r <- terra::aggregate(terra::rast(worldclim_bio_path(worldclim_tifs_all, as.integer(sub("bio", "", v)))), 18, na.rm = TRUE)
    g <- terra::values(r, na.rm = TRUE)[, 1]
    ys <- terra::xyFromCell(r, which(!is.na(terra::values(r)[, 1])))[, 2]
    g <- g[ys > -60]
    a <- cells[[v]]
    tibble::tibble(var = v, au_p5 = stats::quantile(a, 0.05), au_p95 = stats::quantile(a, 0.95),
                   global_p5 = stats::quantile(g, 0.05), global_p95 = stats::quantile(g, 0.95),
                   au_range_pct_of_global = coverage(a, g, log = v %in% wc_precip_amount))
  })

  # added value per response
  add <- purrr::map_dfr(setdiff(names(wc_names), rev_vars), function(v) {
    purrr::map_dfr(c("native", "introduced"), function(g) purrr::map_dfr(c("n_annual", "n_perennial", "frac"), function(r) {
      f0 <- rev_fit_group(dm, rev_vars, g, r); f1 <- rev_fit_group(dm, c(rev_vars, v), g, r)
      tibble::tibble(var = v, group = g, response = r, rse_3var = stats::sigma(f0), rse_drop = stats::sigma(f0) - stats::sigma(f1),
                     r2_3var = summary(f0)$r.squared, r2_gain = summary(f1)$r.squared - summary(f0)$r.squared)
    }))
  })
  add_wide <- add |> dplyr::mutate(col = paste(group, response, sep = "_")) |>
    dplyr::select(var, col, rse_drop) |> tidyr::pivot_wider(names_from = col, values_from = rse_drop)
  table <- tibble::tibble(var = names(wc_names), variable = wc_names) |>
    dplyr::left_join(coll, by = "var") |> dplyr::left_join(glob, by = "var") |> dplyr::left_join(add_wide, by = "var") |>
    dplyr::mutate(dplyr::across(where(is.numeric), ~ signif(.x, 3)))
  list(table = table, added_value = add, axes = axes)
}
